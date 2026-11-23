// sim_hists.C -- recoil QA, simulation level: histograms from one slice of a v3 sample's trees
// (one condor job). plot_recoil.C overlays vacuum / medium / medium_recoil.
//
//   root -b -q 'sim_hists.C+("<sample>", <run>, <first seg>, <last seg>, "<pass1_jobs.list>",
//                            "<weights.txt or empty>", "<out.root>")'
//
// Selection (as compare_sim.C / the genesis filter, at truth level): leading truth jet (anti-kT
// R = 0.4, final-state particles) with pT > 20 GeV and |eta| < 0.7.
//
// Every histogram is filled twice: "w_" with the JEWEL event weight (physical distributions) and
// "u_" without (what an image-based training sample sees). Event e of the sample's merged HepMC
// file is entry e of the trees in segment order; pass1_jobs.list (segment hepmc skip nevents)
// gives each segment's first global event, and weights.txt holds one weight per global event.
// Each tree file's entry count is checked against the job list.
//
// counts: [0] events read, [1] selected, [2] sum w read, [3] sum w selected, [4] files missing.

#include <TFile.h>
#include <TH1D.h>
#include <TMath.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>
#include <TVector2.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <string>
#include <vector>

namespace
{
  const char *TAG = "/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03";

  struct HP
  {
    TH1D *w, *u;
    void fill(double x, double wt, double extra = 1.0) { w->Fill(x, wt * extra); u->Fill(x, extra); }
  };
  std::map<std::string, HP> H;

  void book(const std::string &n, const std::string &t, int nb, double lo, double hi)
  {
    H[n] = {new TH1D(("w_" + n).c_str(), t.c_str(), nb, lo, hi), new TH1D(("u_" + n).c_str(), t.c_str(), nb, lo, hi)};
    H[n].w->Sumw2();
    H[n].u->Sumw2();
  }
  void bookLog(const std::string &n, const std::string &t, int nb, double lo, double hi)
  {
    std::vector<double> e(nb + 1);
    for (int i = 0; i <= nb; ++i) e[i] = lo * std::pow(hi / lo, double(i) / nb);
    H[n] = {new TH1D(("w_" + n).c_str(), t.c_str(), nb, e.data()), new TH1D(("u_" + n).c_str(), t.c_str(), nb, e.data())};
    H[n].w->Sumw2();
    H[n].u->Sumw2();
  }

  // girth and pT-weighted radial profile of a jet from its constituents
  double girth(const std::vector<float> &cpt, const std::vector<float> &ceta, const std::vector<float> &cphi,
               double pt, double eta, double phi, HP *prof, double wt)
  {
    double g = 0;
    for (size_t c = 0; c < cpt.size(); ++c)
    {
      const double dr = std::hypot(ceta[c] - eta, TVector2::Phi_mpi_pi(cphi[c] - phi));
      g += cpt[c] / pt * dr;
      if (prof) prof->fill(dr, wt, cpt[c] / pt);
    }
    return g;
  }
}  // namespace

void sim_hists(const char *sample, int run, int first, int last, const char *joblist, const char *weightsFile,
               const char *outfile)
{
  // segment -> first global event, nevents
  std::map<int, std::pair<long, long>> seg;
  {
    std::ifstream jl(joblist);
    long s, skip, n, e = 0;
    std::string f;
    while (jl >> s >> f >> skip >> n) { seg[(int) s] = {e, n}; e += n; }
  }
  std::vector<float> wts;
  if (weightsFile && *weightsFile)
  {
    std::ifstream wf(weightsFile);
    long lo = seg.count(first) ? seg[first].first : 0, hi = seg.count(last) ? seg[last].first + seg[last].second : 0;
    std::string line;
    long i = 0;
    wts.reserve(hi - lo);
    while (std::getline(wf, line) && i < hi) { if (i >= lo) wts.push_back(std::stof(line)); ++i; }
    if (i < hi) { printf("ERROR: %s has only %ld weights, need %ld\n", weightsFile, i, hi); gSystem->Exit(1); }
  }
  const long wbase = seg.count(first) ? seg[first].first : 0;

  TFile out(outfile, "RECREATE");
  book("tlead_pt", ";leading truth jet p_{T} [GeV]", 30, 20, 80);
  book("tlead_girth", ";leading truth jet girth", 40, 0, 0.2);
  book("tlead_nconst", ";leading truth jet constituents", 40, 0, 40);
  book("tlead_profile", ";#DeltaR (constituent, leading truth jet axis);#sum p_{T}/p_{T}^{jet} per jet", 8, 0, 0.4);
  bookLog("tlead_cpt", ";leading truth jet constituent p_{T} [GeV];constituents per jet", 30, 0.1, 50);
  book("xj", ";x_{J} = p_{T,2}/p_{T,1} (truth, |#Delta#phi|>3#pi/4; 0 = no partner #geq 10 GeV)", 20, 0, 1);
  book("match_eff", ";leading truth jet has a reco match (#DeltaR<0.3)", 2, 0, 2);
  book("resp", ";p_{T}^{reco} / p_{T}^{truth} (matched leading jet)", 40, 0, 1.6);
  book("rmatch_girth", ";matched reco jet girth (towers)", 40, 0, 0.3);
  book("rmatch_nconst", ";matched reco jet constituents (towers)", 40, 0, 40);
  book("rmatch_profile", ";#DeltaR (tower, matched reco jet axis);#sum p_{T}/p_{T}^{jet} per jet", 8, 0, 0.4);
  book("rlead_pt", ";leading reco jet p_{T} [GeV]", 40, 0, 80);
  book("e_em", ";EMCal energy per event [GeV]", 50, 0, 100);
  book("e_ih", ";iHCal energy per event [GeV]", 50, 0, 20);
  book("e_oh", ";oHCal energy per event [GeV]", 50, 0, 50);
  book("e_tot", ";total calorimeter energy per event [GeV]", 50, 0, 150);
  book("ntow", ";towers with E > 50 MeV", 50, 0, 250);
  // calorimeter energy around the leading truth jet: what the images carry
  book("calo_ring", ";#DeltaR (tower centre, leading truth jet axis);mean tower energy per event [GeV]", 15, 0, 1.5);
  book("calo_dphi", ";|#Delta#phi| (tower, leading truth jet), |#Delta#eta|<0.4;mean tower energy per event [GeV]", 32, 0, TMath::Pi());
  TH1D counts("counts", "read, selected, sumw read, sumw selected, files missing", 5, 0, 5);

  long nread = 0, nsel = 0, nmiss = 0;
  double swr = 0, sws = 0;
  for (int s = first; s <= last; ++s)
  {
    if (!seg.count(s)) continue;
    TString fn = Form("%s/trees/%s/trees_%s-%010d-%06d.root", TAG, sample, sample, run, s);
    TFile *f = TFile::Open(fn);
    if (!f || f->IsZombie()) { nmiss++; delete f; continue; }
    TTree *jt = (TTree *) f->Get("jettree"), *tt = (TTree *) f->Get("towertree");
    if (!jt || !tt || jt->GetEntries() != seg[s].second)
    {
      printf("ERROR: %s has %lld entries, job list says %ld\n", fn.Data(), jt ? jt->GetEntries() : -1LL, seg[s].second);
      gSystem->Exit(1);
    }
    std::vector<float> *tpt = nullptr, *teta = nullptr, *tphi = nullptr, *rpt = nullptr, *reta = nullptr, *rphi = nullptr;
    std::vector<std::vector<float>> *tcpt = nullptr, *tceta = nullptr, *tcphi = nullptr, *rcpt = nullptr, *rceta = nullptr, *rcphi = nullptr;
    std::vector<float> *em = nullptr, *ih = nullptr, *oh = nullptr;
    std::vector<int> *etabin = nullptr, *phibin = nullptr;
    jt->SetBranchAddress("tjet_pt", &tpt);
    jt->SetBranchAddress("tjet_eta", &teta);
    jt->SetBranchAddress("tjet_phi", &tphi);
    jt->SetBranchAddress("tjet_constit_pt", &tcpt);
    jt->SetBranchAddress("tjet_constit_eta", &tceta);
    jt->SetBranchAddress("tjet_constit_phi", &tcphi);
    jt->SetBranchAddress("rjet_pt", &rpt);
    jt->SetBranchAddress("rjet_eta", &reta);
    jt->SetBranchAddress("rjet_phi", &rphi);
    jt->SetBranchAddress("rjet_constit_pt", &rcpt);
    jt->SetBranchAddress("rjet_constit_eta", &rceta);
    jt->SetBranchAddress("rjet_constit_phi", &rcphi);
    tt->SetBranchAddress("emcalenergy", &em);
    tt->SetBranchAddress("ihcalenergy", &ih);
    tt->SetBranchAddress("ohcalenergy", &oh);
    tt->SetBranchAddress("etabin", &etabin);
    tt->SetBranchAddress("phibin", &phibin);

    const long n = jt->GetEntries();
    for (long i = 0; i < n; ++i)
    {
      const double w = wts.empty() ? 1.0 : wts[seg[s].first + i - wbase];
      jt->GetEntry(i);
      nread++;
      swr += w;
      int it = -1;
      for (size_t k = 0; k < tpt->size(); ++k)
        if (it < 0 || tpt->at(k) > tpt->at(it)) it = (int) k;
      if (it < 0 || tpt->at(it) < 20 || std::fabs(teta->at(it)) >= 0.7) continue;
      tt->GetEntry(i);
      nsel++;
      sws += w;

      const double pt = tpt->at(it), eta = teta->at(it), phi = tphi->at(it);
      H["tlead_pt"].fill(pt, w);
      H["tlead_girth"].fill(girth(tcpt->at(it), tceta->at(it), tcphi->at(it), pt, eta, phi, &H["tlead_profile"], w), w);
      H["tlead_nconst"].fill(tcpt->at(it).size(), w);
      for (float c : tcpt->at(it)) H["tlead_cpt"].fill(c, w);

      double p2 = 0;
      for (size_t k = 0; k < tpt->size(); ++k)
        if ((int) k != it && std::fabs(TVector2::Phi_mpi_pi(tphi->at(k) - phi)) > 0.75 * TMath::Pi()) p2 = std::max(p2, (double) tpt->at(k));
      H["xj"].fill(std::min(p2 / pt, 0.9999), w);

      int ir = -1;
      double best = 0.3, rl = 0;
      for (size_t k = 0; k < rpt->size(); ++k)
      {
        rl = std::max(rl, (double) rpt->at(k));
        const double dr = std::hypot(reta->at(k) - eta, TVector2::Phi_mpi_pi(rphi->at(k) - phi));
        if (dr < best) { best = dr; ir = (int) k; }
      }
      H["rlead_pt"].fill(rl, w);
      H["match_eff"].fill(ir >= 0 ? 1 : 0, w);
      if (ir >= 0)
      {
        H["resp"].fill(rpt->at(ir) / pt, w);
        H["rmatch_nconst"].fill(rcpt->at(ir).size(), w);
        H["rmatch_girth"].fill(girth(rcpt->at(ir), rceta->at(ir), rcphi->at(ir), rpt->at(ir), reta->at(ir), rphi->at(ir),
                                     &H["rmatch_profile"], w), w);
      }

      double se = 0, si = 0, so = 0;
      int nt = 0;
      for (size_t k = 0; k < em->size(); ++k)
      {
        const double a = std::max(0.f, em->at(k)), b = std::max(0.f, ih->at(k)), c = std::max(0.f, oh->at(k));
        se += a; si += b; so += c;
        const double e = a + b + c;
        if (e > 0.05) nt++;
        if (e <= 0) continue;
        // 24 x 64 HCal grid, eta [-1.1, 1.1], phi [0, 2 pi] (as make_images.C)
        const double teta_c = -1.1 + (etabin->at(k) + 0.5) * 2.2 / 24, tphi_c = (phibin->at(k) + 0.5) * TMath::TwoPi() / 64;
        const double dphi = TVector2::Phi_mpi_pi(tphi_c - phi), deta = teta_c - eta;
        H["calo_ring"].fill(std::hypot(deta, dphi), w, e);
        if (std::fabs(deta) < 0.4) H["calo_dphi"].fill(std::fabs(dphi), w, e);
      }
      H["e_em"].fill(se, w);
      H["e_ih"].fill(si, w);
      H["e_oh"].fill(so, w);
      H["e_tot"].fill(se + si + so, w);
      H["ntow"].fill(nt, w);
    }
    f->Close();
    delete f;
  }
  counts.SetBinContent(1, nread);
  counts.SetBinContent(2, nsel);
  counts.SetBinContent(3, swr);
  counts.SetBinContent(4, sws);
  counts.SetBinContent(5, nmiss);
  out.cd();
  out.Write();
  out.Close();
  printf("%s segments %d-%d: read %ld, selected %ld, files missing %ld, weights %s\n", sample, first, last, nread, nsel,
         nmiss, wts.empty() ? "none" : "applied");
}
