// plot_recoil.C -- recoil QA plots: vacuum vs medium (no recoils) vs medium_recoil, v3 tag.
//
//   root -b -q 'plot_recoil.C+("<data dir>", "<out dir>")'
//
// Inputs (made by run_gen.sh / run_sim.sh, see README.md next to this file):
//   <data>/gen_<sample>.root   qa/jewel/jetqa on hepmc/<sample>_all.hepmc (selection: leading R=0.4
//                              jet, |eta| < 0.7, pT > 20 GeV)
//   <data>/sim_<sample>.root   hadd of sim_hists.C over all of the sample's trees (same selection on
//                              the leading truth jet)
// Output: <out>/qa_recoil.pdf, page*.png, and a summary table on stdout.
//
// Generator page 1 is the leading-jet yield per generated event (weighted, so proportional to the
// cross section) and its ratio to vacuum. All other panels are shapes: normalised to unit area, or,
// for profiles ("per jet" / "per event"), divided by the (weighted) number of selected events.
// "weighted" = JEWEL event weights applied (physical); "unweighted" = as a training sample sees it.

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cstdio>
#include <string>
#include <vector>

namespace
{
  const char *kS[3] = {"vacuum", "medium", "medium_recoil"};
  const char *kL[3] = {"vacuum", "medium, no recoils", "medium, recoils (subtracted)"};
  const int kC[3] = {kBlack, kBlue + 1, kRed + 1};
  const int kM[3] = {20, 21, 33};

  TH1D *get(TFile *f, const std::string &n, int i)
  {
    TH1D *h = (TH1D *) f->Get(n.c_str());
    if (!h) { printf("missing %s in %s\n", n.c_str(), f->GetName()); gSystem->Exit(1); }
    h = (TH1D *) h->Clone(Form("%s_%d", n.c_str(), i));
    h->SetDirectory(nullptr);
    h->SetLineColor(kC[i]);
    h->SetMarkerColor(kC[i]);
    h->SetMarkerStyle(kM[i]);
    h->SetMarkerSize(0.8);
    h->SetLineWidth(2);
    return h;
  }

  // three curves on top, ratio to vacuum below
  void panel(TPad *pad, TH1D *h[3], const char *title, bool logy, const char *ylab = nullptr)
  {
    pad->cd();
    TPad *up = new TPad(Form("u_%s", h[0]->GetName()), "", 0, 0.32, 1, 1);
    TPad *dn = new TPad(Form("d_%s", h[0]->GetName()), "", 0, 0, 1, 0.32);
    up->SetBottomMargin(0.02);
    up->SetLeftMargin(0.14);
    dn->SetLeftMargin(0.14);
    dn->SetTopMargin(0.02);
    dn->SetBottomMargin(0.3);
    up->Draw();
    dn->Draw();
    up->cd();
    up->SetLogy(logy);
    double mx = 0, mn = 1e30;
    for (int i = 0; i < 3; ++i) { mx = std::max(mx, h[i]->GetMaximum()); mn = std::min(mn, h[i]->GetMinimum(0)); }
    h[0]->SetTitle(title);
    h[0]->GetXaxis()->SetLabelSize(0);
    if (ylab) h[0]->GetYaxis()->SetTitle(ylab);
    h[0]->GetYaxis()->SetTitleSize(0.05);
    h[0]->GetYaxis()->SetTitleOffset(1.3);
    h[0]->SetMaximum(logy ? mx * 8 : mx * 1.35);
    h[0]->SetMinimum(logy ? std::max(mn * 0.5, mx * 1e-7) : 0);
    h[0]->Draw("e1");
    h[1]->Draw("e1 same");
    h[2]->Draw("e1 same");
    TLegend *l = new TLegend(0.50, 0.70, 0.89, 0.89);
    l->SetBorderSize(0);
    l->SetFillStyle(0);
    l->SetTextSize(0.042);
    for (int i = 0; i < 3; ++i) l->AddEntry(h[i], kL[i], "lp");
    l->Draw();
    dn->cd();
    TH1D *rr[3] = {nullptr, nullptr, nullptr};
    double rmax = 2.2;  // grow the ratio axis to fit, but ignore bins with > 30% error
    for (int i = 1; i < 3; ++i)
    {
      rr[i] = (TH1D *) h[i]->Clone(Form("r_%s", h[i]->GetName()));
      rr[i]->Divide(h[0]);
      for (int b = 1; b <= rr[i]->GetNbinsX(); ++b)
        if (rr[i]->GetBinContent(b) > 0 && rr[i]->GetBinError(b) < 0.3 * rr[i]->GetBinContent(b))
          rmax = std::max(rmax, 1.15 * rr[i]->GetBinContent(b));
    }
    rmax = std::min(rmax, 6.0);
    for (int i = 1; i < 3; ++i)
    {
      TH1D *r = rr[i];
      r->SetTitle("");
      r->GetYaxis()->SetTitle("ratio to vacuum");
      r->GetYaxis()->SetRangeUser(0, rmax);
      r->GetYaxis()->SetNdivisions(505);
      r->GetYaxis()->SetTitleSize(0.09);
      r->GetYaxis()->SetTitleOffset(0.6);
      r->GetYaxis()->SetLabelSize(0.09);
      r->GetXaxis()->SetTitle(h[0]->GetXaxis()->GetTitle());
      r->GetXaxis()->SetTitleSize(0.11);
      r->GetXaxis()->SetLabelSize(0.09);
      r->Draw(i == 1 ? "e1" : "e1 same");
    }
    TLine *one = new TLine(h[0]->GetXaxis()->GetXmin(), 1, h[0]->GetXaxis()->GetXmax(), 1);
    one->SetLineStyle(2);
    one->Draw();
  }

  double mean(TH1D *h) { return h->GetMean(); }
}  // namespace

void plot_recoil(const char *data, const char *outdir)
{
  gStyle->SetOptStat(0);
  gSystem->mkdir(outdir, true);
  TFile *g[3], *s[3];
  for (int i = 0; i < 3; ++i)
  {
    g[i] = TFile::Open(Form("%s/gen_%s.root", data, kS[i]));
    s[i] = TFile::Open(Form("%s/sim_%s.root", data, kS[i]));
    if (!g[i] || !s[i]) { printf("missing input for %s\n", kS[i]); gSystem->Exit(1); }
  }
  TString pdf = Form("%s/qa_recoil.pdf", outdir);
  TCanvas *c = new TCanvas("c", "", 1200, 520);
  c->Print(pdf + "[");
  int page = 0;
  auto flush = [&]() { c->Print(pdf); c->Print(Form("%s/page%02d.png", outdir, ++page)); };

  // ---------------- generator: yields per generated event
  double ngen[3], swsel[3], nsel[3];
  for (int i = 0; i < 3; ++i)
  {
    TH1D *cnt = (TH1D *) g[i]->Get("counts");
    ngen[i] = cnt->GetBinContent(1);
    nsel[i] = cnt->GetBinContent(2);
    swsel[i] = cnt->GetBinContent(4);
  }
  {
    TH1D *h[3], *u[3];
    for (int i = 0; i < 3; ++i)
    {
      h[i] = get(g[i], "w_lead_pt", i);
      h[i]->Scale(1.0 / ngen[i], "width");
      u[i] = get(g[i], "w_sublead_pt", i);
      u[i]->Scale(1.0 / ngen[i], "width");
    }
    c->Clear();
    c->Divide(2, 1);
    panel((TPad *) c->cd(1), h, "generator: leading jet (|#eta|<0.7), weighted", true, "(1/N_{gen}) d#sigma/dp_{T} [arb.]");
    panel((TPad *) c->cd(2), u, "generator: subleading jet (|#eta|<0.7), weighted", true, "(1/N_{gen}) d#sigma/dp_{T} [arb.]");
    flush();
    printf("\n=== generator: leading-jet yield per generated event, ratio to vacuum (weighted) ===\n");
    printf("%-12s %12s %12s\n", "pT [GeV]", "medium/vac", "recoil/vac");
    for (int b = h[0]->FindBin(20.01); b <= h[0]->GetNbinsX(); b += 2)
    {
      auto r = [&](int i) {
        double a = h[i]->GetBinContent(b) + h[i]->GetBinContent(b + 1), v = h[0]->GetBinContent(b) + h[0]->GetBinContent(b + 1);
        return v > 0 ? a / v : 0.0;
      };
      printf("%4.0f-%-7.0f %12.3f %12.3f\n", h[0]->GetXaxis()->GetBinLowEdge(b), h[0]->GetXaxis()->GetBinUpEdge(b + 1), r(1), r(2));
    }
    auto integ = [&](int i) { return h[i]->Integral(h[i]->FindBin(20.01), h[i]->GetNbinsX(), "width"); };
    printf("%-12s %12.3f %12.3f   (all pT > 20 GeV)\n", "integrated", integ(1) / integ(0), integ(2) / integ(0));
  }

  // ---------------- generator: shapes (weighted)
  struct O { const char *n, *t; bool logy; bool prof; };
  std::vector<O> gen = {{"lead_girth", "generator: leading jet girth", false, false},
                        {"lead_profile", "generator: leading jet p_{T} profile", true, true},
                        {"lead_nconst", "generator: leading jet constituents", false, false},
                        {"lead_mass", "generator: leading jet mass", false, false},
                        {"lead_z", "generator: constituent z", true, true},
                        {"nfinal", "generator: final-state particles / event", false, false},
                        {"njets10", "generator: jets > 10 GeV, |#eta|<0.7", false, false},
                        {"lead_eta", "generator: leading jet #eta", false, false}};
  printf("\n=== means (weighted): %-30s %10s %10s %10s ===\n", "observable", "vacuum", "medium", "recoil");
  for (size_t k = 0; k < gen.size(); k += 2)
  {
    c->Clear();
    c->Divide(2, 1);
    for (size_t j = 0; j < 2 && k + j < gen.size(); ++j)
    {
      const O &o = gen[k + j];
      TH1D *h[3];
      for (int i = 0; i < 3; ++i)
      {
        h[i] = get(g[i], std::string("w_") + o.n, i);
        if (o.prof) h[i]->Scale(1.0 / swsel[i], "width");
        else h[i]->Scale(1.0 / h[i]->Integral());
      }
      panel((TPad *) c->cd(j + 1), h, Form("%s, weighted", o.t), o.logy, o.prof ? "per jet" : "normalised");
      printf("gen  %-36s %10.4g %10.4g %10.4g\n", o.n, mean(h[0]), mean(h[1]), mean(h[2]));
    }
    flush();
  }

  // ---------------- simulation (trees): weighted and unweighted
  std::vector<O> sim = {{"tlead_pt", "truth leading jet p_{T}", true, false},
                        {"tlead_girth", "truth leading jet girth", false, false},
                        {"tlead_profile", "truth leading jet p_{T} profile", true, true},
                        {"tlead_nconst", "truth leading jet constituents", false, false},
                        {"tlead_cpt", "truth leading jet constituent p_{T}", true, true},
                        {"xj", "truth dijet x_{J}", false, false},
                        {"resp", "reco/truth p_{T}, matched leading jet", false, false},
                        {"match_eff", "leading truth jet matched to reco jet", false, false},
                        {"rmatch_girth", "matched reco jet girth (towers)", false, false},
                        {"rmatch_profile", "matched reco jet p_{T} profile (towers)", true, true},
                        {"rmatch_nconst", "matched reco jet towers", false, false},
                        {"rlead_pt", "leading reco jet p_{T}", true, false},
                        {"calo_ring", "calorimeter energy around leading truth jet", true, true},
                        {"calo_dphi", "calorimeter energy vs #Delta#phi to leading truth jet", true, true},
                        {"e_tot", "total calorimeter energy", false, false},
                        {"ntow", "towers with E > 50 MeV", false, false},
                        {"e_em", "EMCal energy", false, false},
                        {"e_oh", "oHCal energy", false, false}};
  for (const char *pre : {"w_", "u_"})
  {
    const bool w = std::string(pre) == "w_";
    double norm[3];
    for (int i = 0; i < 3; ++i) norm[i] = ((TH1D *) s[i]->Get("counts"))->GetBinContent(w ? 4 : 2);
    for (size_t k = 0; k < sim.size(); k += 2)
    {
      c->Clear();
      c->Divide(2, 1);
      for (size_t j = 0; j < 2 && k + j < sim.size(); ++j)
      {
        const O &o = sim[k + j];
        TH1D *h[3];
        for (int i = 0; i < 3; ++i)
        {
          h[i] = get(s[i], std::string(pre) + o.n, i);
          if (o.prof) h[i]->Scale(1.0 / norm[i], "width");
          else h[i]->Scale(1.0 / h[i]->Integral());
        }
        panel((TPad *) c->cd(j + 1), h, Form("sim: %s, %s", o.t, w ? "weighted" : "unweighted"), o.logy,
              o.prof ? (std::string(o.n).find("calo") == 0 ? "GeV per event per unit" : "per jet") : "normalised");
        printf("sim%s %-36s %10.4g %10.4g %10.4g\n", w ? "w" : "u", o.n, mean(h[0]), mean(h[1]), mean(h[2]));
      }
      flush();
    }
  }
  // selection fractions
  printf("\n=== event counts ===\n");
  for (int i = 0; i < 3; ++i)
  {
    TH1D *cg = (TH1D *) g[i]->Get("counts"), *cs = (TH1D *) s[i]->Get("counts");
    printf("%-14s gen: read %8.0f sel %7.0f (%.1f%%) | sim: read %8.0f sel %7.0f (%.1f%%), files missing %.0f\n", kS[i],
           cg->GetBinContent(1), cg->GetBinContent(2), 100 * cg->GetBinContent(2) / cg->GetBinContent(1),
           cs->GetBinContent(1), cs->GetBinContent(2), 100 * cs->GetBinContent(2) / cs->GetBinContent(1), cs->GetBinContent(5));
  }
  c->Print(pdf + "]");
  printf("\nwrote %s (%d pages)\n", pdf.Data(), page);
}
