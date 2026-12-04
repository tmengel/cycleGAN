// plot_shapecheck.C -- leading-jet shapes under different subtraction schemes, with vacuum and
// no-recoil for scale.
//
//   root -b -q 'plot_shapecheck.C("<shapes.root (hadd of shapecheck)>", "<qa data dir with gen_*.root>", "<outdir>")'
//
// Weighted, leading R=0.4 jet, |eta| < 0.7, pT > 20 GeV (after each scheme's own subtraction).

void plot_shapecheck(const char *shapefile, const char *gendir, const char *outdir)
{
  gStyle->SetOptStat(0);
  gSystem->mkdir(outdir, true);
  TFile *fs = TFile::Open(shapefile);
  TFile *fv = TFile::Open(Form("%s/gen_vacuum.root", gendir)), *fm = TFile::Open(Form("%s/gen_medium.root", gendir));
  TFile *fp = TFile::Open(Form("%s/gen_medium_recoil.root", gendir));

  struct C { TFile *f; std::string pre; const char *label; int color, style, width; const char *norm; };
  std::vector<C> cs = {{fv, "w_lead_", "vacuum", kAzure + 2, 1, 2, nullptr},
                       {fm, "w_lead_", "no recoils", kOrange + 7, 2, 2, nullptr},
                       {fp, "w_lead_", "recoils, sample as produced (1M)", kBlack, 3, 2, nullptr},
                       {fs, "w_cs10_", "recoils, event-wide CS #DeltaR_{max} = 1.0", kRed + 1, 1, 3, "norm_cs10"},
                       {fs, "w_cs05_", "recoils, event-wide CS #DeltaR_{max} = 0.5", kMagenta + 1, 1, 3, "norm_cs05"},
                       {fs, "w_jetcs_", "recoils, jet-wise CS", kGreen + 2, 1, 3, "norm_jetcs"}};
  struct O { const char *n, *x; bool prof, logy; };
  std::vector<O> os = {{"girth", "leading jet girth", false, false}, {"nconst", "leading jet constituents", false, false},
                       {"mass", "leading jet mass [GeV]", false, false}, {"profile", "#DeltaR to leading jet axis", true, true}};

  TCanvas c("c", "", 1500, 1110);
  c.Divide(2, 2, 0.002, 0.002);
  printf("%-46s %10s %10s %10s %12s %12s\n", "weighted means (profile: pT fraction)", "girth", "nconst", "mass", "f(dR<0.1)", "f(dR>0.3)");
  std::map<std::string, std::vector<double>> row;
  for (size_t k = 0; k < os.size(); ++k)
  {
    c.cd(k + 1);
    gPad->SetLeftMargin(0.13);
    gPad->SetBottomMargin(0.13);
    gPad->SetRightMargin(0.03);
    gPad->SetTopMargin(0.04);
    gPad->SetLogy(os[k].logy);
    TLegend *lg = new TLegend(0.40, 0.60, 0.89, 0.89);
    lg->SetBorderSize(0);
    lg->SetFillStyle(0);
    lg->SetTextSize(0.034);
    double mx = 0;
    std::vector<TH1 *> hs;
    for (auto &s : cs)
    {
      // jetqa names: lead_girth, lead_nconst, lead_mass, lead_profile; shapecheck: girth, nconst, mass, profile
      TH1 *h = (TH1 *) s.f->Get((s.pre + os[k].n).c_str())->Clone(Form("h_%s_%zu", s.label, k));
      double n = 1;
      if (os[k].prof) n = s.norm ? ((TH1 *) s.f->Get(s.norm))->GetBinContent(2) : ((TH1 *) s.f->Get("counts"))->GetBinContent(4);
      if (os[k].prof) { row[s.label].push_back(h->Integral(1, 2) / n); row[s.label].push_back(h->Integral(7, 8) / n); }
      else row[s.label].push_back(h->GetMean());
      if (os[k].prof) h->Scale(1.0 / n, "width"); else h->Scale(1.0 / h->Integral());
      h->SetLineColor(s.color); h->SetLineStyle(s.style); h->SetLineWidth(s.width); h->SetMarkerSize(0);
      h->SetTitle(Form(";%s;%s", os[k].x, os[k].prof ? "(1/p_{T}^{jet}) dp_{T}/d#DeltaR" : "normalised"));
      h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05);
      mx = std::max(mx, h->GetMaximum());
      hs.push_back(h);
      lg->AddEntry(h, s.label, "l");
    }
    hs[0]->SetMaximum(os[k].logy ? mx * 30 : mx * 1.75);
    if (!os[k].logy) hs[0]->SetMinimum(0);
    for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i ? "hist same" : "hist");
    lg->Draw();
  }
  for (auto &s : cs)
    printf("%-46s %10.4f %10.2f %10.2f %12.3f %12.3f\n", s.label, row[s.label][0], row[s.label][1], row[s.label][2], row[s.label][3], row[s.label][4]);
  c.SaveAs(Form("%s/shapecheck.png", outdir));
  c.SaveAs(Form("%s/shapecheck.pdf", outdir));
}
