#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/ParameterSet.h"
#include "art_root_io/TFileService.h"

#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/RecoDataProducts/inc/BkgCluster.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"

#include "TTree.h"

namespace mu2e{

  class ComboHitBkgDiagpbar : public art::EDAnalyzer {
  public:
    struct Config {
      fhicl::Atom<art::InputTag> ComboHitCollection { fhicl::Name("ComboHitCollection") };
      fhicl::Atom<art::InputTag> StrawDigiMCCollection { fhicl::Name("StrawDigiMCCollection") };
      fhicl::Atom<art::InputTag> BkgClusterCollection { fhicl::Name("BkgClusterCollection") };
    };

    explicit ComboHitBkgDiagpbar(const art::EDAnalyzer::Table<Config>& config);

    void beginJob() override;
    void analyze(const art::Event& e) override;
    void endJob() override;

  private:
    bool isSignalPDG(int pdg) const {
      return (pdg == 211 || pdg == -211 || pdg == 13 || pdg == -13);
    }

    art::ProductToken<ComboHitCollection> _chToken;
    art::ProductToken<StrawDigiMCCollection> _mcdigiToken;
    art::ProductToken<BkgClusterCollection> _bkgcToken;

    const ComboHitCollection* _chcol = nullptr;
    const StrawDigiMCCollection* _mcdigis = nullptr;
    const BkgClusterCollection* _bkgccol = nullptr;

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
    float _qual;

    // MC truth labels — based on PDG ID
    // Signal: PDG == 211 (pi+), -211 (pi-), 13 (mu-), -13 (mu+)
    // Background: all other particles
    bool _isSignal;
    bool _isBkg;

    // particle identity — group hits by simId (same particle) or parentSimId (same parent)
    int _simId;
    int _parentSimId;

    // cluster information
    int _clusterId;        // index of BkgCluster this hit belongs to (-1 if not in a cluster)
    bool _clusterIsSignal; // true if the cluster contains signal hits
    bool _clusterIsBkg;    // true if the cluster contains background hits

    // event-level counters
    int _totalsig = 0;
    int _totalbkg = 0;
    int _sigtrue  = 0;
    int _bkgmis   = 0;
  };

  ComboHitBkgDiagpbar::ComboHitBkgDiagpbar(const art::EDAnalyzer::Table<Config>& config) :
    art::EDAnalyzer{config},
    _chToken(consumes<ComboHitCollection>(config().ComboHitCollection())),
    _mcdigiToken(consumes<StrawDigiMCCollection>(config().StrawDigiMCCollection())),
    _bkgcToken(consumes<BkgClusterCollection>(config().BkgClusterCollection()))
  {}

  void ComboHitBkgDiagpbar::beginJob() {
    art::ServiceHandle<art::TFileService> tfs;
    _tree = tfs->make<TTree>("chbkg", "ComboHit pbar/pion/muon truth check");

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
    _tree->Branch("qual",          &_qual,          "qual/F");

    // MC truth labels
    _tree->Branch("isSignal",      &_isSignal,      "isSignal/O");
    _tree->Branch("isBkg",         &_isBkg,         "isBkg/O");

    // particle identity
    _tree->Branch("simId",         &_simId,         "simId/I");
    _tree->Branch("parentSimId",   &_parentSimId,   "parentSimId/I");

    // cluster information
    _tree->Branch("clusterId",      &_clusterId,      "clusterId/I");
    _tree->Branch("clusterIsSignal", &_clusterIsSignal, "clusterIsSignal/O");
    _tree->Branch("clusterIsBkg",   &_clusterIsBkg,   "clusterIsBkg/O");
  }

  void ComboHitBkgDiagpbar::analyze(const art::Event& event) {
    _iev = event.id().event();
    _chcol   = event.getValidHandle(_chToken).product();
    _mcdigis = event.getValidHandle(_mcdigiToken).product();
    _bkgccol = event.getValidHandle(_bkgcToken).product();

    // Build a map from ComboHit index to cluster information
    std::map<size_t, std::pair<int, std::pair<bool, bool>>> chIndexToCluster;
    // map: ch_index -> (clusterId, (isSignal, isBkg))

    for (size_t iclust = 0; iclust < _bkgccol->size(); ++iclust) {
      BkgCluster const& cluster = _bkgccol->at(iclust);
      bool clustIsSignal = false;
      bool clustIsBkg = false;

      // Loop over hits in this cluster to determine its classification
      for (auto const& ich : cluster.hits()) {
        std::vector<StrawDigiIndex> dids;
        _chcol->fillStrawDigiIndices(ich, dids);

        if (!dids.empty()) {
          StrawDigiMC const& mcdigi = _mcdigis->at(dids[0]);
          auto const& sgsp = mcdigi.earlyStrawGasStep();
          if (sgsp.isNonnull()) {
            art::Ptr<SimParticle> const& sp = sgsp->simParticle();
            if (sp.isNonnull()) {
              int pdg = sp->pdgId();
              if (isSignalPDG(pdg))
                clustIsSignal = true;
              else
                clustIsBkg = true;
            }
          }
        }

        // Record mapping for this hit
        chIndexToCluster[ich] = {static_cast<int>(iclust), {clustIsSignal, clustIsBkg}};
      }
    }

    // Now loop over all ComboHits and fill the tree
    for (size_t ich = 0; ich < _chcol->size(); ++ich) {
      ComboHit const& ch = _chcol->at(ich);

      // reco quantities — always filled
      _correctedTime = ch.correctedTime();
      _x             = ch.pos().x();
      _y             = ch.pos().y();
      _z             = ch.pos().z();
      _edep          = ch.energyDep();
      _nStrawHits    = ch.nStrawHits();
      _qual          = ch.qual();
      _flaggedBkg    = ch.flag().hasAllProperties(StrawHitFlag::bkg);

      // MC truth defaults (used when no digi MC or no sim particle available)
      _pdg          = 0;
      _creationCode = -1;
      _isSignal     = false;
      _isBkg        = false;
      _simId        = -1;
      _parentSimId  = -1;
      _clusterId    = -1;
      _clusterIsSignal = false;
      _clusterIsBkg = false;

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
            _creationCode = static_cast<int>(sp->creationCode());

            _isSignal = isSignalPDG(_pdg);
            _isBkg    = !_isSignal;

            _simId       = static_cast<int>(sp->id().asInt());
            _parentSimId = sp->parent().isNonnull()
                             ? static_cast<int>(sp->parent()->id().asInt())
                             : -1;

            // event-level counters
            if (_isSignal)
              _totalsig += ch.nStrawHits();
            else
              _totalbkg += ch.nStrawHits();

            if (_flaggedBkg) {
              if (_isBkg)
                _bkgmis += ch.nStrawHits();
              else
                _sigtrue += ch.nStrawHits();
            }
          }
        }
      }

      // Look up cluster information for this hit
      if (chIndexToCluster.find(ich) != chIndexToCluster.end()) {
        auto const& clusterInfo = chIndexToCluster[ich];
        _clusterId = clusterInfo.first;
        _clusterIsSignal = clusterInfo.second.first;
        _clusterIsBkg = clusterInfo.second.second;
      }

      _tree->Fill();
    }
  }

  void ComboHitBkgDiagpbar::endJob() {
    std::cout << "====================================\n";
    std::cout << " FINAL COUNTS OVER ALL EVENTS\n";
    std::cout << " Total signal hits (π±,μ±) = " << _totalsig << "  True signal hits = " << _sigtrue << "\n";
    std::cout << " Total background hits = "     << _totalbkg << "  Signal mis-tagged hits = " << _bkgmis << "\n";
    std::cout << "====================================\n";
  }
}
using mu2e::ComboHitBkgDiagpbar;
DEFINE_ART_MODULE(ComboHitBkgDiagpbar)
