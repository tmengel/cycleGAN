// plot_girthcmp.C -- leading-jet girth, vacuum vs no-recoil, at tower level (leading reco jet
// pT > 20 GeV, |eta| < 0.7) and at truth level with the same cut. v3 trees, weighted.
//   (tag = v3 tag's qa/recoil/girthcmp; girth_<sample>.root = hadd of chunks/girth_<sample>_*.root)
//   root -b -q 'plot_girthcmp.C("<tag>", "<tag>/girth_tower_vs_truth")'
void plot_girthcmp(const char *dir, const char *out)
{
  gStyle->SetOptStat(0);
  TCanvas c("c", "", 900, 760);
  c.SetLeftMargin(0.14); c.SetBottomMargin(0.13); c.SetTopMargin(0.05); c.SetRightMargin(0.04);
  struct C { const char *s, *h, *label; int color, style, width; };
  std::vector<C> cs = {{"vacuum", "reco20", "vacuum, tower jets", kAzure + 2, 1, 4}, {"medium", "reco20", "no-recoil, tower jets", kOrange + 7, 1, 4},
                       {"vacuum", "truth20", "vacuum, truth jets", kAzure + 2, 2, 2}, {"medium", "truth20", "no-recoil, truth jets", kOrange + 7, 2, 2}};
  TLegend lg(0.17, 0.62, 0.70, 0.80);
  lg.SetBorderSize(0); lg.SetFillStyle(0); lg.SetTextSize(0.034);
  double mean[4];
  for (size_t i = 0; i < cs.size(); ++i)
  {
    TFile *f = TFile::Open(Form("%s/girth_%s.root", dir, cs[i].s));
    TH1 *h = (TH1 *) f->Get(cs[i].h), *m = (TH1 *) f->Get("moments");
    const int k = TString(cs[i].h) == "reco20" ? 1 : 3;
    mean[i] = m->GetBinContent(k + 1) / m->GetBinContent(k);   // full mean, not truncated at 0.2
    h->Rebin(2);
    h->Scale(1.0 / h->Integral(0, h->GetNbinsX() + 1));
    h->SetLineColor(cs[i].color); h->SetLineStyle(cs[i].style); h->SetLineWidth(cs[i].width); h->SetMarkerSize(0);
    h->SetTitle(";leading jet girth;normalised");
    h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetXaxis()->SetLabelSize(0.042); h->GetYaxis()->SetLabelSize(0.042);
    h->GetYaxis()->SetRangeUser(0, 0.25);
    h->Draw(i ? "hist same" : "hist");
    lg.AddEntry(h, Form("%s, mean %.3f", cs[i].label, mean[i]), "l");
  }
  lg.Draw();
  TLatex l; l.SetNDC(); l.SetTextFont(42); l.SetTextSize(0.036);
  l.DrawLatex(0.17, 0.90, "JEWEL v3, #sqrt{s_{NN}} = 200 GeV, 100k events per sample, weighted");
  l.DrawLatex(0.17, 0.85, "leading R = 0.4 jet, p_{T} > 20 GeV, |#eta| < 0.7");
  l.SetTextFont(62);
  l.DrawLatex(0.17, 0.57, Form("mean, no-recoil / vacuum #minus 1:   towers %.1f%%,   truth %.1f%%", 100 * (mean[1] / mean[0] - 1), 100 * (mean[3] / mean[2] - 1)));
  c.SaveAs(Form("%s.png", out));
  printf("means: tower %.4f %.4f  truth %.4f %.4f\n", mean[0], mean[1], mean[2], mean[3]);
}
