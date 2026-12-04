// plot_subcheck.C -- leading-jet yield relative to vacuum for each subtraction scheme.
//
//   root -b -q 'plot_subcheck.C("<subcheck.root (hadd)>", "<qa data dir with gen_*.root>", "<outdir>")'
//
// subcheck.root: hadd of subcheck outputs (medium_recoil_scat events, all schemes on the same
// events). gen_<vacuum|medium|medium_recoil>.root: jetqa on the full v3 samples (qa/recoil).
// Yields are weighted leading-jet (R=0.4, |eta|<0.7) spectra per generated event; all samples
// were generated in 10k-event jobs, so the weights share one normalisation.

void plot_subcheck(const char *subfile, const char *gendir, const char *outdir)
{
  gStyle->SetOptStat(0);
  gSystem->mkdir(outdir, true);
  TFile *fs = TFile::Open(subfile);
  auto gen = [&](const char *s) {
    TFile *f = TFile::Open(Form("%s/gen_%s.root", gendir, s));
    TH1D *h = (TH1D *) f->Get("w_lead_pt")->Clone(Form("g_%s", s));
    h->Scale(1.0 / ((TH1 *) f->Get("counts"))->GetBinContent(1));
    return h;
  };
  TH1D *vac = gen("vacuum"), *med = gen("medium"), *prod = gen("medium_recoil");
  const double nsub = ((TH1 *) fs->Get("counts"))->GetBinContent(1);

  struct V { const char *n, *label; int color, marker; };
  std::vector<V> vs = {{"none", "recoils, no subtraction", kGray + 1, 24},
                       {"4mom", "recoils, 4MomSub (per jet)", kGreen + 2, 20},
                       {"cs10", "recoils, event-wide CS, #DeltaR_{max} = 1.0 (as in the sample)", kRed + 1, 33},
                       {"cs10nl", "recoils, CS 1.0, leftovers dropped", kOrange + 7, 27},
                       {"cs05", "recoils, event-wide CS, #DeltaR_{max} = 0.5", kMagenta + 1, 22},
                       {"cs05nl", "recoils, CS 0.5, leftovers dropped", kViolet + 2, 26}};

  auto ratio = [&](TH1D *h, const char *name) {
    TH1D *r = (TH1D *) h->Rebin(2, name);
    TH1D *v = (TH1D *) vac->Rebin(2, Form("v_%s", name));
    r->Divide(v);
    return r;
  };
  auto integ = [&](TH1D *h, double &err) { return h->IntegralAndError(h->FindBin(20.01), h->GetNbinsX(), err); };

  TCanvas c("c", "", 1080, 800);
  c.SetLeftMargin(0.11);
  c.SetBottomMargin(0.11);
  c.SetRightMargin(0.03);
  c.SetTopMargin(0.04);
  TH1D *frame = new TH1D("frame", ";leading jet p_{T} [GeV];leading-jet yield / vacuum yield", 20, 20, 60);
  frame->GetYaxis()->SetRangeUser(0, 1.45);
  frame->GetXaxis()->SetTitleSize(0.045);
  frame->GetYaxis()->SetTitleSize(0.045);
  frame->GetXaxis()->SetLabelSize(0.04);
  frame->GetYaxis()->SetLabelSize(0.04);
  frame->Draw();
  TLegend *l = new TLegend(0.15, 0.62, 0.89, 0.88);
  l->SetBorderSize(0);
  l->SetFillStyle(0);
  l->SetTextSize(0.034);
  TH1D *rm = ratio(med, "r_med");
  rm->SetLineColor(kBlue + 1); rm->SetMarkerColor(kBlue + 1); rm->SetMarkerStyle(21); rm->SetLineWidth(2);
  rm->Draw("e1 same");
  l->AddEntry(rm, "no recoils (v3 medium, 1M events)", "lp");
  TH1D *rp = ratio(prod, "r_prod");
  rp->SetLineColor(kBlack); rp->SetMarkerColor(kBlack); rp->SetMarkerStyle(25); rp->SetLineWidth(2);
  rp->Draw("e1 same");
  l->AddEntry(rp, "v3 medium_recoil as produced (1M events)", "lp");

  double e, ev;
  const double iv = integ(vac, ev);
  printf("\nleading-jet yield per generated event, pT > 20 GeV, ratio to vacuum (stat. error)\n");
  printf("%-46s %7.3f +- %.3f\n", "no recoils (v3 medium)", integ(med, e) / iv, e / iv);
  printf("%-46s %7.3f +- %.3f\n", "v3 medium_recoil as produced (built-in CS)", integ(prod, e) / iv, e / iv);
  printf("--- same %.0f medium_recoil_scat events, subtracted in the analysis:\n", nsub);
  for (auto &v : vs)
  {
    TH1D *h = (TH1D *) fs->Get(Form("w_%s_lead_pt", v.n))->Clone(Form("s_%s", v.n));
    h->Scale(1.0 / nsub);
    const double i = integ(h, e);
    TH1D *d = (TH1D *) fs->Get(Form("%s_dpt", v.n));
    printf("%-46s %7.3f +- %.3f   <pT - pT(4MomSub)> = %+.2f GeV\n", v.label, i / iv, e / iv, d->GetMean());
    if (TString(v.n).EndsWith("nl")) continue;  // identical to the leftovers-kept curves: table only
    TH1D *r = ratio(h, Form("r_%s", v.n));
    r->SetLineColor(v.color); r->SetMarkerColor(v.color); r->SetMarkerStyle(v.marker); r->SetLineWidth(2);
    r->Draw("e1 same");
    l->AddEntry(r, v.label, "lp");
  }
  l->Draw();
  c.SaveAs(Form("%s/subcheck_yield_ratio.png", outdir));
  c.SaveAs(Form("%s/subcheck_yield_ratio.pdf", outdir));

  TH1 *m = (TH1 *) fs->Get("misc");
  printf("\nper event: %.1f scattering centres, thermal pT inside |y|<1.1 %.1f GeV; left unsubtracted: dRmax 1.0 %.2f GeV, "
         "dRmax 0.5 %.2f GeV (all y); dummies in jets without a matching centre: %.0f\n",
         m->GetBinContent(1) / nsub, m->GetBinContent(8) / nsub, m->GetBinContent(5) / nsub, m->GetBinContent(7) / nsub,
         m->GetBinContent(3));
}
