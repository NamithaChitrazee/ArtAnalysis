//
// Simple MC input diagnostics: MC particles and their corresponding combo hits
//

#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/ParameterSet.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Core/EDAnalyzer.h"
#include "art_root_io/TFileService.h"
#include "TMath.h"
#include "TTree.h"
#include "Math/VectorUtil.h"

#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"

#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"

using std::string;
namespace mu2e
{
  class BkgMCInputDiag : public art::EDAnalyzer {
    public:
      struct Config {
        using Name = fhicl::Name;
        using Comment = fhicl::Comment;
        fhicl::Atom<art::InputTag> ComboHitCollection{   Name("ComboHitCollection"),    Comment("ComboHit collection name") };
        fhicl::Atom<art::InputTag> StrawDigiMCCollection{ Name("StrawDigiMCCollection"), Comment("StrawDigiMC collection name") };
      };

      explicit BkgMCInputDiag(const art::EDAnalyzer::Table<Config>& config);
      virtual ~BkgMCInputDiag();
      virtual void beginJob();
      virtual void analyze(const art::Event& e);

    private:
      art::ProductToken<ComboHitCollection> _chToken;
      art::ProductToken<StrawDigiMCCollection> _mcdigisToken;

      const ComboHitCollection* _chcol;
      const StrawDigiMCCollection* _mcdigis;

      // Output tree
      TTree* _tree = 0;
      int _iev = 0;
      int _ihit = 0;

      // Per-hit MC info
      float _hitX = 0;
      float _hitY = 0;
      float _hitZ = 0;
      float _hitTime = 0;
      int _simID = -1;
      int _creationCode = -1;
      int _pdg = 0;
  };

  BkgMCInputDiag::BkgMCInputDiag(const art::EDAnalyzer::Table<Config>& config) :
    art::EDAnalyzer{config},
    _chToken{ consumes<ComboHitCollection>(config().ComboHitCollection()) },
    _mcdigisToken{ consumes<StrawDigiMCCollection>(config().StrawDigiMCCollection()) }
  {}

  BkgMCInputDiag::~BkgMCInputDiag(){}

  void BkgMCInputDiag::beginJob() {
    art::ServiceHandle<art::TFileService> tfs;
    _tree = tfs->make<TTree>("mcinput", "MC input diagnostics");
    _tree->Branch("iev", &_iev, "iev/I");
    _tree->Branch("ihit", &_ihit, "ihit/I");
    _tree->Branch("hitX", &_hitX, "hitX/F");
    _tree->Branch("hitY", &_hitY, "hitY/F");
    _tree->Branch("hitZ", &_hitZ, "hitZ/F");
    _tree->Branch("hitTime", &_hitTime, "hitTime/F");
    _tree->Branch("simID", &_simID, "simID/I");
    _tree->Branch("creationCode", &_creationCode, "creationCode/I");
    _tree->Branch("pdg", &_pdg, "pdg/I");
  }

  void BkgMCInputDiag::analyze(const art::Event& event) {
    auto chH = event.getValidHandle(_chToken);
    _chcol = chH.product();

    auto mcdH = event.getValidHandle(_mcdigisToken);
    _mcdigis = mcdH.product();

    _ihit = 0;
    for (size_t ich = 0; ich < _chcol->size(); ++ich) {
      ComboHit const& ch = _chcol->at(ich);

      // Get hit position and time
      _hitX = ch.pos().X();
      _hitY = ch.pos().Y();
      _hitZ = ch.pos().Z();
      _hitTime = ch.correctedTime();

      // Get MC info from first StrawDigi
      _simID = -1;
      _creationCode = -1;
      _pdg = 0;

      std::vector<StrawDigiIndex> dids;
      _chcol->fillStrawDigiIndices(ich, dids);
      if (!dids.empty()) {
        StrawDigiMC const& mcdigi = _mcdigis->at(dids[0]);
        auto const& sgsp = mcdigi.earlyStrawGasStep();
        if (sgsp.isNonnull()) {
          art::Ptr<SimParticle> const& spp = sgsp->simParticle();
          if (spp.isNonnull()) {
            _simID = spp.key();
            _creationCode = spp->creationCode();
            _pdg = spp->pdgId();
          }
        }
      }

      _tree->Fill();
      ++_ihit;
    }

    ++_iev;
  }

} // mu2e namespace

using mu2e::BkgMCInputDiag;
DEFINE_ART_MODULE(BkgMCInputDiag)
