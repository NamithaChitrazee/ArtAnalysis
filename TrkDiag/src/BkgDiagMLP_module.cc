//
// Training data generator for single-hit cluster ML cleanup
// Extracts features for single-hit clusters near multi-hit clusters
//
#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/ParameterSet.h"
#include "art/Framework/Core/EDAnalyzer.h"
#include "art_root_io/TFileService.h"
#include "TTree.h"
#include "Math/VectorUtil.h"

#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/BkgCluster.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"

#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"

using std::string;
namespace mu2e
{
  class BkgDiagMLP : public art::EDAnalyzer {
    public:

      struct Config {
        using Name = fhicl::Name;
        using Comment = fhicl::Comment;
        fhicl::Atom<art::InputTag>    ComboHitCollection{       Name("ComboHitCollection"),        Comment("ComboHit collection name") };
        fhicl::Atom<art::InputTag>    BkgClusterCollection{     Name("BkgClusterCollection"),      Comment("BackgroundCluster collection name") };
        fhicl::Atom<art::InputTag>    StrawDigiMCCollection{    Name("StrawDigiMCCollection"),     Comment("StrawDigiMC collection name") };
        fhicl::Atom<float>            cutDeltaTime{             Name("CutDeltaTime"),              Comment("Max time diff to consider nearby cluster [ns]"), 10.0f };
        fhicl::Atom<float>            cutDeltaPhi{              Name("CutDeltaPhi"),               Comment("Max delta-phi to consider nearby cluster [degrees]"), 10.0f };
     };

      explicit BkgDiagMLP(const art::EDAnalyzer::Table<Config>& config);
      virtual ~BkgDiagMLP();
      virtual void beginJob();
      virtual void analyze(const art::Event& e);

    private:
      bool findData(const art::Event& e);

      art::ProductToken<ComboHitCollection> _chToken;
      art::ProductToken<BkgClusterCollection> _bkgcToken;
      art::ProductToken<StrawDigiMCCollection> _mcdigisToken;

      const ComboHitCollection* _chcol;
      const StrawDigiMCCollection *_mcdigis;
      const BkgClusterCollection *_bkgccol;

      float _cutDeltaTime;
      float _cutDeltaPhi;

      TTree* _tree = nullptr;

      // Event-level branches
      int _iev;

      // Single-hit cluster branches
      int _singleSize;           // number of hits in single-hit cluster (should be 1)
      float _singleTime;         // corrected time of single hit
      float _singleX, _singleY, _singleZ;
      float _singlePhi;          // azimuthal angle (cluster)
      float _singleQual;         // quality metric
      float _singleWireRes;      // wire resolution
      float _singleHcostRes;     // hcost resolution
      float _singleHphiRes;      // hphi resolution
      float _singleEnergyDep;    // energy deposition
      float _singleTransRes;     // transverse resolution
      float _singleUPos;         // position along wire
      float _singleVPos;         // position perpendicular to wire
      float _singleHitPhi;       // azimuthal angle (hit)
      float _singleTimeRes;      // time resolution
      float _singleWireDist;     // wire distance
      float _singleDriftTime;    // drift time
      int _singleCreationCode;   // MC creation code
      int _singleNStrawHits;     // number of straw hits

      // Nearest multi-hit cluster branches
      int _multiSize;            // number of hits in nearest multi-hit cluster
      float _multiTime;          // corrected time of multi-hit cluster
      float _multiX, _multiY, _multiZ;
      float _multiPhi;           // azimuthal angle
      float _multiCreationCode;  // MC creation code (mostly from first hit)

      // Distance/angle branches
      float _deltaT;             // time difference to nearest multi-hit
      float _deltaPhi;           // azimuthal angle difference to nearest multi-hit (radians)
      float _deltaPhiDeg;        // azimuthal angle difference (degrees)
      float _distance3D;         // 3D distance to nearest multi-hit cluster

      // MC truth branches
      int _singleIsBkg;          // 0 if signal, 1 if background (creationCode)
      int _multiIsBkg;           // 0 if signal, 1 if background

      // ML quality branches
      float _singleKerasQ;       // keras quality of single-hit cluster
      float _multiKerasQ;        // keras quality of multi-hit cluster
  };

  BkgDiagMLP::BkgDiagMLP(const art::EDAnalyzer::Table<Config>& config) :
    art::EDAnalyzer(config),
    _chToken(consumes<ComboHitCollection>(config().ComboHitCollection())),
    _bkgcToken(consumes<BkgClusterCollection>(config().BkgClusterCollection())),
    _mcdigisToken(consumes<StrawDigiMCCollection>(config().StrawDigiMCCollection())),
    _cutDeltaTime(config().cutDeltaTime()),
    _cutDeltaPhi(config().cutDeltaPhi() * M_PI / 180.0f)
  {
  }

  BkgDiagMLP::~BkgDiagMLP() {}

  void BkgDiagMLP::beginJob() {
    art::ServiceHandle<art::TFileService> tfs;
    _tree = tfs->make<TTree>("singlMLPData", "Single-hit cluster MLP training data");

    _tree->Branch("iev",                &_iev,                "iev/I");

    _tree->Branch("singleSize",         &_singleSize,         "singleSize/I");
    _tree->Branch("singleTime",         &_singleTime,         "singleTime/F");
    _tree->Branch("singleX",            &_singleX,            "singleX/F");
    _tree->Branch("singleY",            &_singleY,            "singleY/F");
    _tree->Branch("singleZ",            &_singleZ,            "singleZ/F");
    _tree->Branch("singlePhi",          &_singlePhi,          "singlePhi/F");
    _tree->Branch("singleQual",         &_singleQual,         "singleQual/F");
    _tree->Branch("singleWireRes",      &_singleWireRes,      "singleWireRes/F");
    _tree->Branch("singleHcostRes",     &_singleHcostRes,     "singleHcostRes/F");
    _tree->Branch("singleHphiRes",      &_singleHphiRes,      "singleHphiRes/F");
    _tree->Branch("singleEnergyDep",    &_singleEnergyDep,    "singleEnergyDep/F");
    _tree->Branch("singleTransRes",     &_singleTransRes,     "singleTransRes/F");
    _tree->Branch("singleUPos",         &_singleUPos,         "singleUPos/F");
    _tree->Branch("singleVPos",         &_singleVPos,         "singleVPos/F");
    _tree->Branch("singleHitPhi",       &_singleHitPhi,       "singleHitPhi/F");
    _tree->Branch("singleTimeRes",      &_singleTimeRes,      "singleTimeRes/F");
    _tree->Branch("singleWireDist",     &_singleWireDist,     "singleWireDist/F");
    _tree->Branch("singleDriftTime",    &_singleDriftTime,    "singleDriftTime/F");
    _tree->Branch("singleCreationCode", &_singleCreationCode, "singleCreationCode/I");
    _tree->Branch("singleNStrawHits",   &_singleNStrawHits,   "singleNStrawHits/I");

    _tree->Branch("multiSize",          &_multiSize,          "multiSize/I");
    _tree->Branch("multiTime",          &_multiTime,          "multiTime/F");
    _tree->Branch("multiX",             &_multiX,             "multiX/F");
    _tree->Branch("multiY",             &_multiY,             "multiY/F");
    _tree->Branch("multiZ",             &_multiZ,             "multiZ/F");
    _tree->Branch("multiPhi",           &_multiPhi,           "multiPhi/F");
    _tree->Branch("multiCreationCode",  &_multiCreationCode,  "multiCreationCode/I");

    _tree->Branch("deltaT",             &_deltaT,             "deltaT/F");
    _tree->Branch("deltaPhi",           &_deltaPhi,           "deltaPhi/F");
    _tree->Branch("deltaPhiDeg",        &_deltaPhiDeg,        "deltaPhiDeg/F");
    _tree->Branch("distance3D",         &_distance3D,         "distance3D/F");

    _tree->Branch("singleIsBkg",        &_singleIsBkg,        "singleIsBkg/I");
    _tree->Branch("multiIsBkg",         &_multiIsBkg,         "multiIsBkg/I");

    _tree->Branch("singleKerasQ",       &_singleKerasQ,       "singleKerasQ/F");
    _tree->Branch("multiKerasQ",        &_multiKerasQ,        "multiKerasQ/F");
  }

  bool BkgDiagMLP::findData(const art::Event& e)
  {
    _chcol = e.getValidHandle(_chToken).product();
    _mcdigis = e.getValidHandle(_mcdigisToken).product();
    _bkgccol = e.getValidHandle(_bkgcToken).product();
    return true;
  }

  void BkgDiagMLP::analyze(const art::Event& e)
  {
    if (!findData(e)) return;

    _iev = e.id().event();

    // Separate single-hit and multi-hit clusters
    std::vector<const BkgCluster*> singleHitClusters, multiHitClusters;
    for (const auto& cluster : *_bkgccol) {
      if (cluster.hits().size() == 1) {
        singleHitClusters.push_back(&cluster);
      } else if (cluster.hits().size() > 1) {
        multiHitClusters.push_back(&cluster);
      }
    }

    // Process each single-hit cluster
    for (const auto& singleCluster : singleHitClusters) {
      int singleHitIdx = singleCluster->hits()[0];
      const ComboHit& singleHit = _chcol->at(singleHitIdx);

      _singleSize = 1;
      _singleTime = singleHit.correctedTime();
      _singleX = singleHit.pos().x();
      _singleY = singleHit.pos().y();
      _singleZ = singleHit.pos().z();
      _singlePhi = std::atan2(_singleY, _singleX);
      _singleQual = singleHit.qual();
      _singleWireRes = singleHit.wireRes();
      _singleHcostRes = singleHit.hcostRes();
      _singleHphiRes = singleHit.hphiRes();
      _singleEnergyDep = singleHit.energyDep();
      _singleTransRes = singleHit.transRes();
      _singleUPos = singleHit.uPos();
      _singleVPos = singleHit.vPos();
      _singleHitPhi = singleHit.phi();
      _singleTimeRes = singleHit.timeRes();
      _singleWireDist = singleHit.wireDist();
      _singleDriftTime = singleHit.driftTime();
      _singleNStrawHits = singleHit.nStrawHits();
      _singleKerasQ = singleCluster->getKerasQ();

      // Get MC truth for single hit
      std::vector<StrawDigiIndex> dids;
      _chcol->fillStrawDigiIndices(singleHitIdx, dids);
      _singleCreationCode = -1;
      _singleIsBkg = -1;

      if (!dids.empty()) {
        StrawDigiMC const& mcdigi = _mcdigis->at(dids[0]);
        auto const& sgsp = mcdigi.earlyStrawGasStep();
        if (sgsp.isNonnull()) {
          art::Ptr<SimParticle> const& sp = sgsp->simParticle();
          if (sp.isNonnull()) {
            _singleCreationCode = static_cast<int>(sp->creationCode());
            _singleIsBkg = (_singleCreationCode == 168) ? 0 : 1;
          }
        }
      }

      // Find nearest multi-hit cluster within cuts
      float bestDeltaT = std::numeric_limits<float>::max();
      float bestDeltaPhi = std::numeric_limits<float>::max();
      float bestDistance3D = std::numeric_limits<float>::max();
      const BkgCluster* bestMultiCluster = nullptr;

      for (const auto& multiCluster : multiHitClusters) {
        float dt = std::abs(singleCluster->time() - multiCluster->time());
        if (dt > _cutDeltaTime) continue;

        float dphi = multiCluster->pos().phi() - _singlePhi;
        dphi = std::abs(std::atan2(std::sin(dphi), std::cos(dphi)));
        if (dphi > _cutDeltaPhi) continue;

        float dx = multiCluster->pos().x() - _singleX;
        float dy = multiCluster->pos().y() - _singleY;
        float dz = multiCluster->pos().z() - _singleZ;
        float dist = std::sqrt(dx*dx + dy*dy + dz*dz);

        if (dist < bestDistance3D) {
          bestDistance3D = dist;
          bestDeltaT = dt;
          bestDeltaPhi = dphi;
          bestMultiCluster = multiCluster;
        }
      }

      if (bestMultiCluster != nullptr) {
        _multiSize = bestMultiCluster->hits().size();
        _multiTime = bestMultiCluster->time();
        _multiX = bestMultiCluster->pos().x();
        _multiY = bestMultiCluster->pos().y();
        _multiZ = bestMultiCluster->pos().z();
        _multiPhi = bestMultiCluster->pos().phi();
        _deltaT = bestDeltaT;
        _deltaPhi = bestDeltaPhi;
        _deltaPhiDeg = bestDeltaPhi * 180.0f / M_PI;
        _distance3D = bestDistance3D;
        _multiKerasQ = bestMultiCluster->getKerasQ();

        // Get MC truth for multi-hit cluster (from first hit)
        int multiFirstHitIdx = bestMultiCluster->hits()[0];
        std::vector<StrawDigiIndex> multiDids;
        _chcol->fillStrawDigiIndices(multiFirstHitIdx, multiDids);
        _multiCreationCode = -1;
        _multiIsBkg = -1;

        if (!multiDids.empty()) {
          StrawDigiMC const& mcdigi = _mcdigis->at(multiDids[0]);
          auto const& sgsp = mcdigi.earlyStrawGasStep();
          if (sgsp.isNonnull()) {
            art::Ptr<SimParticle> const& sp = sgsp->simParticle();
            if (sp.isNonnull()) {
              _multiCreationCode = static_cast<int>(sp->creationCode());
              _multiIsBkg = (_multiCreationCode == 168) ? 0 : 1;
            }
          }
        }

        _tree->Fill();
      }
    }
  }
}

using mu2e::BkgDiagMLP;
DEFINE_ART_MODULE(BkgDiagMLP)
