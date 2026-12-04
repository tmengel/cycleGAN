// make_slide_figs.C -- single-panel figures for slides/v3_recoil (same style as qa/v3_plots/make_figs.C),
// vacuum vs no-recoil vs recoil, from the recoil QA data (see README.md here).
//
//   root -b -q 'make_slide_figs.C("<qa data dir>", "<out dir>")'
//
// gen_*  generator level (gen_<sample>.root), weighted, leading R=0.4 jet pT > 20 GeV, |eta| < 0.7
// sim_*  after GEANT4 (sim_<sample>.root), same selection on the leading truth jet
// evt_*  one calorimeter image of medium_recoil and of medium_recoil_hijing (same JEWEL event)

const char *TAG = "/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03";
const char *SN[3] = {"vacuum", "medium", "medium_recoil"};
const char *SL[3] = {"vacuum", "no-recoil", "recoil"};
const int SC[3] = {kAzure + 2, kOrange + 7, kGreen + 3};
const int SS[3] = {1, 2, 1};

void label(const char *l1, const char *l2 = nullptr, double x = 0.17, double y = 0.89)
{
  TLatex l;
  l.SetNDC();
  l.SetTextFont(42);
  l.SetTextSize(0.045);
  l.DrawLatex(x, y, "#bf{#it{sPHENIX}} Simulation");
  l.SetTextSize(0.038);
  l.DrawLatex(x, y - 0.055, l1);
  if (l2) l.DrawLatex(x, y - 0.105, l2);
}
void styleh(TH1 *h, int i)
{
  h->SetLineColor(SC[i]);
  h->SetLineWidth(3);
  h->SetLineStyle(SS[i]);
  h->SetMarkerSize(0);
  h->SetStats(0);
  h->GetXaxis()->SetTitleSize(0.05);
  h->GetYaxis()->SetTitleSize(0.05);
  h->GetXaxis()->SetLabelSize(0.045);
  h->GetYaxis()->SetLabelSize(0.045);
  h->GetYaxis()->SetTitleOffset(1.05);
}

// mode: 0 = unit area, 1 = per selected jet/event (profile), 2 = per generated event (yield)
void fig(TFile *f[3], const char *hname, const char *xt, const char *yt, bool logy, int mode, double norm[3],
         const char *l1, const char *l2, const char *out, bool mean = true, double xlo = 0, double xhi = 0)
{
  TCanvas c("c", "", 888, 585);
  c.SetLeftMargin(0.13);
  c.SetBottomMargin(0.14);
  c.SetRightMargin(0.03);
  c.SetTopMargin(0.04);
  c.SetLogy(logy);
  TH1 *h[3];
  double mx = 0, mn = 1e30;
  for (int i = 0; i < 3; ++i)
  {
    h[i] = (TH1 *) f[i]->Get(hname)->Clone(Form("h%d", i));
    const double m = h[i]->GetMean();
    if (mode == 0) h[i]->Scale(1.0 / h[i]->Integral());
    else h[i]->Scale(1.0 / norm[i], "width");
    styleh(h[i], i);
    h[i]->SetTitle(Form(";%s;%s", xt, yt));
    if (xhi > xlo) h[i]->GetXaxis()->SetRangeUser(xlo, xhi);
    mx = std::max(mx, h[i]->GetMaximum());
    mn = std::min(mn, h[i]->GetMinimum(0));
    h[i]->SetUniqueID(0);
    h[i]->SetName(Form("%s %.3g", SL[i], m));
  }
  h[0]->SetMaximum(logy ? mx * std::min(std::pow(mx / mn, 0.5), 300.) : mx * 1.45);
  h[0]->SetMinimum(logy ? mn * 0.5 : 0);
  for (int i = 0; i < 3; ++i) h[i]->Draw(i ? "hist same" : "hist");
  label(l1, l2);
  TLegend lg(0.60, 0.70, 0.95, 0.93);
  lg.SetBorderSize(0);
  lg.SetFillStyle(0);
  lg.SetTextSize(0.04);
  for (int i = 0; i < 3; ++i)
  {
    TString n = h[i]->GetName();
    TString val = n(n.Last(' ') + 1, n.Length());
    lg.AddEntry(h[i], mean ? Form("%s, mean %s", SL[i], val.Data()) : SL[i], "l");
  }
  lg.Draw();
  c.SaveAs(Form("%s.png", out));
}

void make_slide_figs(const char *data, const char *out)
{
  gROOT->SetBatch(kTRUE);
  gSystem->mkdir(out, true);
  TFile *g[3], *s[3];
  double ngen[3], gsel[3], ssel_w[3], ssel_u[3];
  for (int i = 0; i < 3; ++i)
  {
    g[i] = TFile::Open(Form("%s/gen_%s.root", data, SN[i]));
    s[i] = TFile::Open(Form("%s/sim_%s.root", data, SN[i]));
    ngen[i] = ((TH1 *) g[i]->Get("counts"))->GetBinContent(1);
    gsel[i] = ((TH1 *) g[i]->Get("counts"))->GetBinContent(4);
    ssel_w[i] = ((TH1 *) s[i]->Get("counts"))->GetBinContent(4);
    ssel_u[i] = ((TH1 *) s[i]->Get("counts"))->GetBinContent(2);
  }
  const char *G1 = "JEWEL 2.6.0, #sqrt{s_{NN}} = 200 GeV", *G2 = "generator level, weighted";
  fig(g, "w_lead_pt", "leading jet p_{T} [GeV]", "yield per generated event [arb.]", true, 2, ngen, G1, G2, Form("%s/gen_lead_pt", out), false, 20, 80);
  fig(g, "w_lead_girth", "leading jet girth", "normalised", false, 0, nullptr, G1, G2, Form("%s/gen_lead_girth", out));
  fig(g, "w_lead_nconst", "leading jet constituents", "normalised", false, 0, nullptr, G1, G2, Form("%s/gen_lead_nconst", out));
  fig(g, "w_lead_mass", "leading jet mass [GeV]", "normalised", false, 0, nullptr, G1, G2, Form("%s/gen_lead_mass", out));
  fig(g, "w_nfinal", "final-state particles / event", "normalised", false, 0, nullptr, G1, G2, Form("%s/gen_nfinal", out));
  fig(g, "w_lead_profile", "#DeltaR to leading jet axis", "(1/p_{T}^{jet}) dp_{T}/d#DeltaR", true, 1, gsel, G1, G2, Form("%s/gen_lead_profile", out), false);

  // yield ratio to vacuum
  {
    TCanvas c("c", "", 700, 560);
    c.SetLeftMargin(0.16);
    c.SetBottomMargin(0.14);
    TH1 *v = (TH1 *) g[0]->Get("w_lead_pt")->Clone("v");
    v->Scale(1.0 / ngen[0]);
    v->Rebin(2);
    TLegend lg(0.45, 0.58, 0.9, 0.70);
    lg.SetBorderSize(0);
    lg.SetFillStyle(0);
    lg.SetTextSize(0.04);
    for (int i = 1; i < 3; ++i)
    {
      TH1 *r = (TH1 *) g[i]->Get("w_lead_pt")->Clone(Form("r%d", i));
      r->Scale(1.0 / ngen[i]);
      const double tot = r->Integral(r->FindBin(20.01), r->GetNbinsX()) / (v->Integral(v->FindBin(20.01), v->GetNbinsX()));
      r->Rebin(2);
      r->Divide(v);
      styleh(r, i);
      r->SetMarkerColor(SC[i]);
      r->SetMarkerStyle(i == 1 ? 21 : 20);
      r->SetMarkerSize(1.0);
      r->SetLineStyle(1);
      r->SetLineWidth(2);
      r->SetTitle(";leading jet p_{T} [GeV];yield / vacuum yield");
      r->GetXaxis()->SetRangeUser(20, 70);
      r->GetYaxis()->SetRangeUser(0, 1.0);
      r->Draw(i == 1 ? "e1" : "e1 same");
      lg.AddEntry(r, Form("%s / vacuum: %.3f", SL[i], tot), "lp");
    }
    label(G1, "generator level, weighted, R = 0.4, |#eta| < 0.7");
    lg.Draw();
    c.SaveAs(Form("%s/gen_yield_ratio.png", out));
  }

  const char *S1 = "JEWEL #sqrt{s_{NN}} = 200 GeV, full GEANT4", *S2 = "leading truth jet p_{T} > 20 GeV, |#eta| < 0.7";
  fig(s, "u_resp", "p_{T}^{reco} / p_{T}^{truth} (matched leading jet)", "normalised", false, 0, nullptr, S1, S2, Form("%s/sim_resp", out));
  fig(s, "u_rlead_pt", "leading reco jet p_{T} [GeV]", "normalised", true, 0, nullptr, S1, S2, Form("%s/sim_rlead_pt", out), false);
  fig(s, "u_e_tot", "total calorimeter energy [GeV]", "normalised", false, 0, nullptr, S1, S2, Form("%s/sim_e_tot", out));
  fig(s, "u_ntow", "towers with E > 50 MeV", "normalised", false, 0, nullptr, S1, S2, Form("%s/sim_ntow", out));
  fig(s, "u_calo_ring", "#DeltaR (tower, leading truth jet axis)", "dE/d#DeltaR per event [GeV]", true, 1, ssel_u, S1, S2, Form("%s/sim_calo_ring", out), false);
  fig(s, "u_rmatch_profile", "#DeltaR (tower, matched reco jet axis)", "(1/p_{T}^{jet}) dp_{T}/d#DeltaR", true, 1, ssel_u, S1, S2, Form("%s/sim_rmatch_profile", out), false);

  // event displays: the highest-energy event among the first 10 of segment 100, alone and with HIJING
  gStyle->SetPalette(kBird);
  int best = 0;
  double emax = -1;
  {
    TFile *f = TFile::Open(Form("%s/images/medium_recoil/images_medium_recoil-0000003000-000100.root", TAG));
    for (int e = 0; e < 10; ++e)
    {
      TH2 *h = (TH2 *) f->Get(Form("h_eta_phi_cent0_file100_evt%d", e));
      if (h && h->Integral() > emax) { emax = h->Integral(); best = e; }
    }
  }
  int bestm = 0;
  emax = -1;
  {
    TFile *f = TFile::Open(Form("%s/images/medium/images_medium-0000002000-000100.root", TAG));
    for (int e = 0; e < 10; ++e)
    {
      TH2 *h = (TH2 *) f->Get(Form("h_eta_phi_cent0_file100_evt%d", e));
      if (h && h->Integral() > emax) { emax = h->Integral(); bestm = e; }
    }
  }
  struct E { const char *dir, *title; int run, evt; };
  for (auto p : {E{"medium", "JEWEL no-recoil", 2000, bestm}, E{"medium_recoil", "JEWEL recoil", 3000, best},
                 E{"medium_hijing", "JEWEL no-recoil + HIJING", 2000, bestm}, E{"medium_recoil_hijing", "JEWEL recoil + HIJING", 3000, best}})
  {
    TFile *f = TFile::Open(Form("%s/images/%s/images_%s-%010d-000100.root", TAG, p.dir, p.dir, p.run));
    TH2 *h = (TH2 *) f->Get(Form("h_eta_phi_cent0_file100_evt%d", p.evt));
    if (!h) { printf("missing image in %s\n", p.dir); continue; }
    TCanvas c("c", "", 700, 980);
    c.SetRightMargin(0.19);
    c.SetLeftMargin(0.13);
    c.SetBottomMargin(0.09);
    c.SetTopMargin(0.07);
    h->SetStats(0);
    h->SetTitle(";#eta;#phi [rad]");
    h->GetZaxis()->SetTitle("E [GeV]");
    h->GetZaxis()->SetTitleOffset(1.2);
    h->SetMinimum(1e-3);
    h->Draw("colz");
    TLatex l;
    l.SetNDC();
    l.SetTextFont(42);
    l.SetTextSize(0.042);
    l.DrawLatex(0.13, 0.95, Form("%s  (#SigmaE = %.0f GeV)", p.title, h->Integral()));
    c.SaveAs(Form("%s/evt_%s.png", out, p.dir));
  }
}
