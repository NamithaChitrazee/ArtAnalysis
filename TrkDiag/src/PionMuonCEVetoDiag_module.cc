#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/ParameterSet.h"
#include "art_root_io/TFileService.h"

#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/StrawHitFlag.hh"
#include "Offline/MCDataProducts/inc/StrawDigiMC.hh"
#include "Offline/MCDataProducts/inc/SimParticle.hh"
#include "Offline/MCDataProducts/inc/ProcessCode.hh"

#include "TTree.h"
#include <iostream>

namespace mu2e {

  class PionMuonCEVetoDiag : public art::EDAnalyzer {
  public:
    struct Config {
      fhicl::Atom<art::InputTag> ComboHitCollection   { fhicl::Name("ComboHitCollection") };
      fhicl::Atom<art::InputTag> StrawDigiMCCollection{ fhicl::Name("StrawDigiMCCollection") };
    };

    explicit PionMuonCEVetoDiag(const art::EDAnalyzer::Table<Config>& config);

    void beginJob() override;
    void analyze(const art::Event& e) override;
    void endJob() override;

  private:
    art::ProductToken<ComboHitCollection>    _chToken;
    art::ProductToken<StrawDigiMCCollection> _mcdigiToken;

    TTree* _tree = nullptr;

    // per-hit branches
    int  _iev;
    int  _pdg;
    int  _creationCode;
    bool _flaggedBkg;
    bool  _isPion;      // |pdg| == 211 or pdg == 111
    bool  _isMuon;      // |pdg| == 13
    bool  _isCE;        // pdg == 11 && creationCode == 168
    bool  _isLowPElec;  // |pdg| == 11 && start |p| < 20 MeV/c
    float _startMom;    // start 3-momentum magnitude (MeV/c)

    // cumulative straw-hit counters
    // pions
    int _totalPion       = 0;
    int _vetoedPion      = 0;
    // muons
    int _totalMuon       = 0;
    int _vetoedMuon      = 0;
    // CE (pdg==11, creationCode==168)
    int _totalCE         = 0;
    int _vetoedCE        = 0;
    // low-momentum electrons/positrons (|pdg|==11, |p|<20 MeV/c)
    int _totalLowPElec   = 0;
    int _vetoedLowPElec  = 0;

    static bool pionPdg(int pdg)  { return pdg == 211 || pdg == -211 || pdg == 111; }
    static bool muonPdg(int pdg)  { return pdg == 13  || pdg == -13; }
    static bool elecPdg(int pdg)  { return pdg == 11  || pdg == -11; }
  };

  PionMuonCEVetoDiag::PionMuonCEVetoDiag(const art::EDAnalyzer::Table<Config>& config) :
    art::EDAnalyzer{config},
    _chToken   (consumes<ComboHitCollection>   (config().ComboHitCollection())),
    _mcdigiToken(consumes<StrawDigiMCCollection>(config().StrawDigiMCCollection()))
  {}

  void PionMuonCEVetoDiag::beginJob() {
    art::ServiceHandle<art::TFileService> tfs;
    _tree = tfs->make<TTree>("pmceveto", "Pion/Muon/CE veto diagnostics");

    _tree->Branch("iev",          &_iev,          "iev/I");
    _tree->Branch("pdg",          &_pdg,          "pdg/I");
    _tree->Branch("creationCode", &_creationCode, "creationCode/I");
    _tree->Branch("flaggedBkg",   &_flaggedBkg,   "flaggedBkg/O");
    _tree->Branch("isPion",       &_isPion,       "isPion/O");
    _tree->Branch("isMuon",       &_isMuon,       "isMuon/O");
    _tree->Branch("isCE",         &_isCE,         "isCE/O");
    _tree->Branch("isLowPElec",   &_isLowPElec,   "isLowPElec/O");
    _tree->Branch("startMom",     &_startMom,     "startMom/F");
  }

  void PionMuonCEVetoDiag::analyze(const art::Event& event) {
    _iev = event.id().event();

    auto const& chcol   = *event.getValidHandle(_chToken);
    auto const& mcdigis = *event.getValidHandle(_mcdigiToken);

    for (size_t ich = 0; ich < chcol.size(); ++ich) {
      ComboHit const& ch = chcol.at(ich);

      _pdg          = 0;
      _creationCode = -1;
      _flaggedBkg   = ch.flag().hasAllProperties(StrawHitFlag::bkg);
      _isPion       = false;
      _isMuon       = false;
      _isCE         = false;
      _isLowPElec   = false;
      _startMom     = -1.0f;

      std::vector<StrawDigiIndex> dids;
      chcol.fillStrawDigiIndices(ich, dids);

      if (!dids.empty()) {
        StrawDigiMC const& mcdigi = mcdigis.at(dids[0]);
        auto const& sgsp = mcdigi.earlyStrawGasStep();
        if (sgsp.isNonnull()) {
          art::Ptr<SimParticle> const& sp = sgsp->simParticle();
          if (sp.isNonnull()) {
            _pdg          = sp->pdgId();
            _creationCode = static_cast<int>(sp->creationCode());

            _startMom   = static_cast<float>(sp->startMomentum().vect().mag());

            _isPion     = pionPdg(_pdg);
            _isMuon     = muonPdg(_pdg);
            _isCE       = (_pdg == 11 &&
                           sp->creationCode() == ProcessCode::mu2eCeMinusLeadingLog);
            _isLowPElec = elecPdg(_pdg) && _startMom < 20.0f;

            int nsh = ch.nStrawHits();

            if (_isPion) {
              _totalPion += nsh;
              if (_flaggedBkg) _vetoedPion += nsh;
            }
            if (_isMuon) {
              _totalMuon += nsh;
              if (_flaggedBkg) _vetoedMuon += nsh;
            }
            if (_isCE) {
              _totalCE += nsh;
              if (_flaggedBkg) _vetoedCE += nsh;
            }
            if (_isLowPElec) {
              _totalLowPElec += nsh;
              if (_flaggedBkg) _vetoedLowPElec += nsh;
            }
          }
        }
      }

      _tree->Fill();
    }
  }

  void PionMuonCEVetoDiag::endJob() {
    auto pct = [](int num, int den) -> double {
      return den > 0 ? 100.0 * num / den : 0.0;
    };

    std::cout << "\n========================================\n";
    std::cout << " PION / MUON / CE VETO SUMMARY (straw hits)\n";
    std::cout << "----------------------------------------\n";
    std::cout << " Pions  (pdg = +-211, 111):\n";
    std::cout << "   Total = " << _totalPion
              << "   Vetoed as bkg = " << _vetoedPion
              << "  (" << pct(_vetoedPion, _totalPion) << "%)\n";
    std::cout << " Muons  (pdg = +-13):\n";
    std::cout << "   Total = " << _totalMuon
              << "   Vetoed as bkg = " << _vetoedMuon
              << "  (" << pct(_vetoedMuon, _totalMuon) << "%)\n";
    std::cout << " CE     (pdg = 11, creationCode = 168):\n";
    std::cout << "   Total = " << _totalCE
              << "   Vetoed as bkg = " << _vetoedCE
              << "  (" << pct(_vetoedCE, _totalCE) << "%)\n";
    std::cout << " Low-p e+/e- (|pdg| = 11, start |p| < 20 MeV/c):\n";
    std::cout << "   Total = " << _totalLowPElec
              << "   Vetoed as bkg = " << _vetoedLowPElec
              << "  (" << pct(_vetoedLowPElec, _totalLowPElec) << "%)\n";
    std::cout << "========================================\n\n";
  }

} // namespace mu2e

using mu2e::PionMuonCEVetoDiag;
DEFINE_ART_MODULE(PionMuonCEVetoDiag)
