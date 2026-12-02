#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/ParameterSet.h"
#include "art_root_io/TFileService.h"

#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "ArtAnalysis/TrkDiag/inc/BkgMCMatch.hh"

#include "TTree.h"

namespace mu2e{

  class ComboHitBkgDiag : public art::EDAnalyzer {
  public:
    struct Config {
      fhicl::Atom<art::InputTag> ComboHitCollection { fhicl::Name("ComboHitCollection") };
      fhicl::Atom<art::InputTag> StrawDigiMCCollection { fhicl::Name("StrawDigiMCCollection") };
    };

    explicit ComboHitBkgDiag(const art::EDAnalyzer::Table<Config>& config);

    void beginJob() override;
    void analyze(const art::Event& e) override;
    void endJob() override;

  private:
    art::ProductToken<ComboHitCollection> _chToken;
    art::ProductToken<StrawDigiMCCollection> _mcdigiToken;

    const ComboHitCollection* _chcol = nullptr;
    const StrawDigiMCCollection* _mcdigis = nullptr;

    TTree* _tree = nullptr;

    // existing branches
    int  _iev;
    int  _creationCode;
    int  _pdg;
    bool _flaggedBkg;

    // clustering input features
    float _correctedTime;
    float _x;
    float _y;
    float _z;
    float _edep;
    int   _nStrawHits;

    // MC truth labels
    bool _isSignal;   // processCode == 167 (mu2eCeMinusEndpoint) or 168 (mu2eCeMinusLeadingLog)
    bool _isBkg;      // processCode in BkgMCMatch::isBackground list

    // particle identity — group hits by simId (same particle) or parentSimId (same parent)
    int _simId;
    int _parentSimId;

    // event-level counters
    int _totalce  = 0;
    int _totalbkg = 0;
    int _totalsig = 0;
    int _cemis    = 0;
    int _bkgtrue  = 0;
    int _sigmis   = 0;
  };

  ComboHitBkgDiag::ComboHitBkgDiag(const art::EDAnalyzer::Table<Config>& config) :
    art::EDAnalyzer{config},
    _chToken(consumes<ComboHitCollection>(config().ComboHitCollection())),
    _mcdigiToken(consumes<StrawDigiMCCollection>(config().StrawDigiMCCollection()))
  {}

  void ComboHitBkgDiag::beginJob() {
    art::ServiceHandle<art::TFileService> tfs;
    _tree = tfs->make<TTree>("chbkg", "ComboHit background truth check");

    _tree->Branch("iev",           &_iev,           "iev/I");
    _tree->Branch("creationCode",  &_creationCode,  "creationCode/I");
    _tree->Branch("pdg",           &_pdg,           "pdg/I");
    _tree->Branch("flaggedBkg",    &_flaggedBkg,    "flaggedBkg/O");

    // clustering input features (same quantities DBSCAN operates on)
    _tree->Branch("correctedTime", &_correctedTime, "correctedTime/F");
    _tree->Branch("x",             &_x,             "x/F");
    _tree->Branch("y",             &_y,             "y/F");
    _tree->Branch("z",             &_z,             "z/F");
    _tree->Branch("edep",          &_edep,          "edep/F");
    _tree->Branch("nStrawHits",    &_nStrawHits,    "nStrawHits/I");

    // MC truth labels
    _tree->Branch("isSignal",      &_isSignal,      "isSignal/O");
    _tree->Branch("isBkg",         &_isBkg,         "isBkg/O");

    // particle identity
    _tree->Branch("simId",         &_simId,         "simId/I");
    _tree->Branch("parentSimId",   &_parentSimId,   "parentSimId/I");
  }

  void ComboHitBkgDiag::analyze(const art::Event& event) {
    _iev = event.id().event();
    _chcol   = event.getValidHandle(_chToken).product();
    _mcdigis = event.getValidHandle(_mcdigiToken).product();

    for (size_t ich = 0; ich < _chcol->size(); ++ich) {
      ComboHit const& ch = _chcol->at(ich);

      // reco quantities — always filled
      _correctedTime = ch.correctedTime();
      _x             = ch.pos().x();
      _y             = ch.pos().y();
      _z             = ch.pos().z();
      _edep          = ch.energyDep();
      _nStrawHits    = ch.nStrawHits();
      _flaggedBkg    = ch.flag().hasAllProperties(StrawHitFlag::bkg);

      // MC truth defaults (used when no digi MC or no sim particle available)
      _pdg          = 0;
      _creationCode = -1;
      _isSignal     = false;
      _isBkg        = false;
      _simId        = -1;
      _parentSimId  = -1;

      std::vector<StrawDigiIndex> dids;
      _chcol->fillStrawDigiIndices(ich, dids);

      if (!dids.empty()) {
        // Use the first StrawDigi as representative of the ComboHit
        StrawDigiMC const& mcdigi = _mcdigis->at(dids[0]);
        auto const& sgsp = mcdigi.earlyStrawGasStep();
        if (sgsp.isNonnull()) {
          art::Ptr<SimParticle> const& sp = sgsp->simParticle();
          if (sp.isNonnull()) {
            _pdg          = sp->pdgId();
            ProcessCode pCode = sp->creationCode();
            _creationCode = static_cast<int>(pCode);

            _isSignal = (pCode == ProcessCode::mu2eCeMinusEndpoint ||
                         pCode == ProcessCode::mu2eCeMinusLeadingLog);
            _isBkg    = BkgMCMatch::isBackground(pCode);

            _simId       = static_cast<int>(sp->id().asInt());
            _parentSimId = sp->parent().isNonnull()
                             ? static_cast<int>(sp->parent()->id().asInt())
                             : -1;

            // event-level counters
            if (BkgMCMatch::isCE(pCode))
              _totalce += ch.nStrawHits();
            else if (_isBkg)
              _totalbkg += ch.nStrawHits();
            else
              _totalsig += ch.nStrawHits();

            if (_flaggedBkg) {
              if (_isBkg)
                _bkgtrue += ch.nStrawHits();
              else if (BkgMCMatch::isCE(pCode))
                _cemis += ch.nStrawHits();
              else
                _sigmis += ch.nStrawHits();
            }
          }
        }
      }

      _tree->Fill();
    }
  }

  void ComboHitBkgDiag::endJob() {
    std::cout << "====================================\n";
    std::cout << " FINAL COUNTS OVER ALL EVENTS\n";
    std::cout << " Total background hits = " << _totalbkg << "  True background hits = " << _bkgtrue << "\n";
    std::cout << " Total CE hits = "         << _totalce  << "  CE mis-tagged hits = "   << _cemis   << "\n";
    std::cout << " Total Signal hits = "     << _totalsig << "  Signal mis-tagged hits = " << _sigmis << "\n";
    std::cout << "====================================\n";
  }
}
using mu2e::ComboHitBkgDiag;
DEFINE_ART_MODULE(ComboHitBkgDiag)
