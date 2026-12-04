// leading-jet girth at tower level and truth level with explicit selections, weighted, from v3 trees
#include <TFile.h>
#include <TH1D.h>
#include <TTree.h>
#include <TVector2.h>
#include <fstream>
#include <map>
#include <vector>
#include <string>
#include <cmath>
struct Acc { double sw = 0, swx = 0, swin = 0, swxin = 0; long n = 0;
  void add(double g, double w) { sw += w; swx += w * g; n++; if (g < 0.2) { swin += w; swxin += w * g; } } };
double girthOf(const std::vector<float> &cpt, const std::vector<float> &ceta, const std::vector<float> &cphi, double pt, double eta, double phi)
{ double g = 0; for (size_t c = 0; c < cpt.size(); ++c) g += cpt[c] / pt * std::hypot(ceta[c] - eta, TVector2::Phi_mpi_pi(cphi[c] - phi)); return g; }
void girthcmp(const char *sample, int run, int first, int nseg, const char *joblist, const char *wfile, const char *outfile)
{
  const char *TAG = "/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03";
  std::map<int, std::pair<long, long>> seg;
  { std::ifstream jl(joblist); long s, skip, n, e = 0; std::string f; while (jl >> s >> f >> skip >> n) { seg[(int) s] = {e, n}; e += n; } }
  std::vector<float> w; { std::ifstream wf(wfile); std::string l; long hi = seg[first + nseg - 1].first + seg[first + nseg - 1].second; while ((long) w.size() < hi && std::getline(wf, l)) w.push_back(std::stof(l)); }
  Acc reco20, truth20, truthAll, recoMatch; long nev = 0;
  TH1D hr("reco20", ";leading jet girth", 40, 0, 0.2), ht("truth20", ";leading jet girth", 40, 0, 0.2), ha("truth10", ";leading jet girth", 40, 0, 0.2), hm("moments", "sw, swx per selection (reco20, truth20, truth10)", 6, 0, 6);
  hr.Sumw2(); ht.Sumw2(); ha.Sumw2();
  for (int s = first; s < first + nseg; ++s)
  {
    TFile *f = TFile::Open(Form("%s/trees/%s/trees_%s-%010d-%06d.root", TAG, sample, sample, run, s));
    if (!f || f->IsZombie()) continue;
    TTree *jt = (TTree *) f->Get("jettree");
    std::vector<float> *tp = 0, *te = 0, *tf = 0, *rp = 0, *re = 0, *rf = 0;
    std::vector<std::vector<float>> *tcp = 0, *tce = 0, *tcf = 0, *rcp = 0, *rce = 0, *rcf = 0;
    jt->SetBranchAddress("tjet_pt", &tp); jt->SetBranchAddress("tjet_eta", &te); jt->SetBranchAddress("tjet_phi", &tf);
    jt->SetBranchAddress("tjet_constit_pt", &tcp); jt->SetBranchAddress("tjet_constit_eta", &tce); jt->SetBranchAddress("tjet_constit_phi", &tcf);
    jt->SetBranchAddress("rjet_pt", &rp); jt->SetBranchAddress("rjet_eta", &re); jt->SetBranchAddress("rjet_phi", &rf);
    jt->SetBranchAddress("rjet_constit_pt", &rcp); jt->SetBranchAddress("rjet_constit_eta", &rce); jt->SetBranchAddress("rjet_constit_phi", &rcf);
    for (long i = 0; i < jt->GetEntries(); ++i)
    {
      jt->GetEntry(i); nev++;
      const double wt = w[seg[s].first + i];
      int ir = -1, it = -1;   // leading jets within |eta| < 0.7
      for (size_t k = 0; k < rp->size(); ++k) if (std::fabs(re->at(k)) < 0.7 && (ir < 0 || rp->at(k) > rp->at(ir))) ir = k;
      for (size_t k = 0; k < tp->size(); ++k) if (std::fabs(te->at(k)) < 0.7 && (it < 0 || tp->at(k) > tp->at(it))) it = k;
      if (ir >= 0 && rp->at(ir) > 20) { const double g = girthOf(rcp->at(ir), rce->at(ir), rcf->at(ir), rp->at(ir), re->at(ir), rf->at(ir)); reco20.add(g, wt); hr.Fill(g, wt); }
      if (it >= 0) { const double g = girthOf(tcp->at(it), tce->at(it), tcf->at(it), tp->at(it), te->at(it), tf->at(it)); truthAll.add(g, wt); ha.Fill(g, wt); if (tp->at(it) > 20) { truth20.add(g, wt); ht.Fill(g, wt); } }
    }
    f->Close(); delete f;
  }
  auto pr = [&](const char *n, Acc &a) { printf("%-14s %-34s N %6ld  mean %.4f   mean within [0,0.2] %.4f\n", sample, n, a.n, a.swx / a.sw, a.swxin / a.swin); };
  hm.SetBinContent(1, reco20.sw); hm.SetBinContent(2, reco20.swx); hm.SetBinContent(3, truth20.sw); hm.SetBinContent(4, truth20.swx); hm.SetBinContent(5, truthAll.sw); hm.SetBinContent(6, truthAll.swx);
  TFile fo(outfile, "RECREATE"); hr.Write(); ht.Write(); ha.Write(); hm.Write(); fo.Close();
  printf("%s: %ld events\n", sample, nev);
  pr("reco tower jet, pT > 20", reco20); pr("truth jet, pT > 20", truth20); pr("truth jet, pT >= 10 (tree cut)", truthAll);
}
