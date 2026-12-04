// event_displays.C -- calorimeter event displays of v3 events with a hard jet, with and without the
// HIJING Au+Au 0-10% underlying event, for vacuum and medium.
//
//   root -b -q 'event_displays.C+("event_displays")'
//   root -b -q 'event_displays.C+("event_displays", 4, 50., 0.7, 0)'   // nPerSample, ptmin, etamax, firstSeg
//
// Selection: leading truth (anti-kT R=0.4, final-state particles) jet with pT > ptmin and |eta| < etamax,
// read from trees/<sample>; the first nPerSample such events from segment firstSeg on. Image i of
// images/<sample>/ and images/<sample>_hijing/ is tree entry i of the same segment, so each event is
// drawn twice: JEWEL alone and JEWEL + its HIJING background. Vacuum and medium are different JEWEL
// events (only the overlay index, hence the background, is shared at equal event number).
//
// Per event, in <outdir>, one plot per file (.png and .pdf), <img> = jewel (JEWEL alone) or hijing
// (JEWEL + HIJING); both images of an event share one energy scale:
//   evt2d_<sample>_<seg>_<evt>_<img>   eta-phi map (linear energy scale)
//   evt3d_<sample>_<seg>_<evt>_<img>   lego plot
// each labelled with the sample, the collision system (not on vacuum JEWEL alone) and the leading truth jet pT.
// plus all of them in event_displays.pdf (merged with ghostscript).

#include <TCanvas.h>
#include <TColor.h>
#include <TFile.h>
#include <TH2.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace
{
const char *TAG = "/sphenix/tg/tg01/jets/tmengel/JEWEL_pp200_signal/v3_2026-10-03";
const char *kSystem = "Au+Au #sqrt{s_{NN}} = 200 GeV 0-10%";

struct Event
{
  std::string sample, title;
  int run, seg, evt;
  float tpt_lead, teta_lead;  // leading truth jet
  float rpt_lead;             // leading reco (tower) jet pT, -1 if none
};

std::string fname(const char *kind, const std::string &dir, int run, int seg)
{
  return Form("%s/%s/%s/%s_%s-%010d-%06d.root", TAG, kind, dir.c_str(), kind, dir.c_str(), run, seg);
}

std::vector<Event> select(const std::string &sample, const std::string &title, int run, int n, double ptmin,
                          double etamax, int firstSeg)
{
  std::vector<Event> out;
  for (int seg = firstSeg; (int) out.size() < n && seg < firstSeg + 5000; ++seg)
  {
    if (gSystem->AccessPathName(fname("images", sample + "_hijing", run, seg).c_str())) continue;
    TFile *f = TFile::Open(fname("trees", sample, run, seg).c_str());
    if (!f || f->IsZombie()) { delete f; continue; }
    TTree *t = (TTree *) f->Get("jettree");
    std::vector<float> *tpt = nullptr, *teta = nullptr, *rpt = nullptr;
    t->SetBranchAddress("tjet_pt", &tpt);
    t->SetBranchAddress("tjet_eta", &teta);
    t->SetBranchAddress("rjet_pt", &rpt);
    for (int i = 0; i < t->GetEntries() && (int) out.size() < n; ++i)
    {
      t->GetEntry(i);
      if (tpt->empty()) continue;
      size_t lead = std::max_element(tpt->begin(), tpt->end()) - tpt->begin();
      if ((*tpt)[lead] < ptmin || std::fabs((*teta)[lead]) > etamax) continue;
      Event e{sample, title, run, seg, i, (*tpt)[lead], (*teta)[lead], -1};
      if (!rpt->empty()) e.rpt_lead = *std::max_element(rpt->begin(), rpt->end());
      out.push_back(e);
    }
    f->Close();
    delete f;
  }
  printf("%s: %zu events with leading truth jet pT > %.0f GeV, |eta| < %.1f\n", sample.c_str(), out.size(),
         ptmin, etamax);
  return out;
}

TH2 *image(const std::string &dir, const Event &e, const char *name)
{
  TFile *f = TFile::Open(fname("images", dir, e.run, e.seg).c_str());
  TH2 *h = (TH2 *) f->Get(Form("h_eta_phi_cent0_file%d_evt%d", e.seg, e.evt));
  h = (TH2 *) h->Clone(name);
  h->SetDirectory(nullptr);
  f->Close();
  delete f;
  return h;
}

void label(double x, double y, const char *s, double size = 0.045, int align = 11, int font = 42)
{
  TLatex l;
  l.SetNDC();
  l.SetTextFont(font);
  l.SetTextSize(size);
  l.SetTextAlign(align);
  l.DrawLatex(x, y, s);
}

void draw2d(const Event &e, TH2 *h, const char *title, bool sys, double zmax, const std::string &stem)
{
  gStyle->SetPalette(kBird);
  TCanvas c("c2d", "", 760, 680);
  c.SetRightMargin(0.17);
  c.SetLeftMargin(0.12);
  c.SetBottomMargin(0.14);
  c.SetTopMargin(0.19);
  h->SetStats(0);
  h->SetTitle(";#eta;#phi [rad]");
  h->GetZaxis()->SetTitle("E [GeV]");
  h->GetZaxis()->SetTitleOffset(1.3);
  h->GetXaxis()->SetTitleSize(0.05);
  h->GetYaxis()->SetTitleSize(0.05);
  h->SetMinimum(0);
  h->SetMaximum(zmax);
  h->Draw("colz");
  label(0.12, 0.94, title, 0.042);
  if (sys) label(0.12, 0.89, kSystem, 0.036);
  label(0.12, sys ? 0.84 : 0.89, Form("leading jet p_{T} = %.1f GeV", e.tpt_lead), 0.036);
  c.SaveAs((stem + ".png").c_str());
  c.SaveAs((stem + ".pdf").c_str());
}

void draw3d(const Event &e, TH2 *hin, const char *title, bool sys, double zmax, const std::string &stem)
{
  // yellow -> orange -> dark red, as in the cycleGAN illustration
  double stops[4] = {0.0, 0.35, 0.7, 1.0};
  double r[4] = {1.00, 1.00, 0.95, 0.65};
  double g[4] = {0.93, 0.75, 0.35, 0.05};
  double b[4] = {0.60, 0.35, 0.15, 0.10};
  TColor::CreateGradientColorTable(4, stops, r, g, b, 99);
  gStyle->SetNumberContours(99);

  TCanvas c("c3d", "", 900, 700);
  c.SetTheta(30);
  c.SetPhi(-50);
  c.SetTopMargin(0.17);
  c.SetBottomMargin(0.08);
  c.SetLeftMargin(0.14);
  c.SetRightMargin(0.04);
  TH2 *h = (TH2 *) hin->Clone("lego");
  h->SetDirectory(nullptr);
  h->SetStats(0);
  h->SetTitle("");
  h->GetXaxis()->SetTitle("#eta");
  h->GetYaxis()->SetTitle("#phi");
  h->GetZaxis()->SetTitle("Energy (GeV)");
  for (auto *a : {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()})
  {
    a->SetTitleSize(0.045);
    a->SetLabelSize(0.035);
    a->CenterTitle();
  }
  h->GetXaxis()->SetTitleOffset(1.6);
  h->GetYaxis()->SetTitleOffset(1.8);
  h->GetZaxis()->SetTitleOffset(1.5);
  h->SetMinimum(0);
  h->SetMaximum(zmax);
  h->SetLineColor(kGray + 1);
  h->SetLineWidth(1);
  h->Draw("lego2 0 fb");  // 0: no bars for empty towers; fb: no front/back box
  label(0.03, 0.94, title, 0.042);
  if (sys) label(0.03, 0.885, kSystem, 0.036);
  label(0.03, sys ? 0.83 : 0.885, Form("leading jet p_{T} = %.1f GeV", e.tpt_lead), 0.036);
  c.SaveAs((stem + ".png").c_str());
  c.SaveAs((stem + ".pdf").c_str());
  delete h;
}
}  // namespace

void event_displays(const char *outdir = "event_displays", int nPerSample = 4, double ptmin = 50,
                    double etamax = 0.7, int firstSeg = 0)
{
  gROOT->SetBatch(true);
  gSystem->mkdir(outdir, true);
  gStyle->SetOptTitle(0);

  std::vector<Event> evs = select("vacuum", "vacuum", 1000, nPerSample, ptmin, etamax, firstSeg);
  std::vector<Event> med = select("medium", "medium (no recoils)", 2000, nPerSample, ptmin, etamax, firstSeg);
  evs.insert(evs.end(), med.begin(), med.end());

  std::vector<std::string> pdfs;
  for (auto &e : evs)
  {
    TH2 *hj = image(e.sample, e, "h_jewel");
    TH2 *ho = image(e.sample + "_hijing", e, "h_ovl");
    double zmax = std::max(hj->GetMaximum(), ho->GetMaximum());
    std::string base = Form("%s/%%s_%s_%06d_%d_%%s", outdir, e.sample.c_str(), e.seg, e.evt);
    struct Img { const char *tag; TH2 *h; std::string title; };
    for (const Img &im : {Img{"jewel", hj, "JEWEL " + e.title}, Img{"hijing", ho, "JEWEL " + e.title + " + HIJING"}})
    {
      std::string s2 = Form(base.c_str(), "evt2d", im.tag), s3 = Form(base.c_str(), "evt3d", im.tag);
      // vacuum JEWEL alone is no Au+Au event: no collision-system line there
      bool sys = !(e.sample == "vacuum" && std::string(im.tag) == "jewel");
      draw2d(e, im.h, im.title.c_str(), sys, 1.05 * zmax, s2);
      draw3d(e, im.h, im.title.c_str(), sys, 1.1 * zmax, s3);
      pdfs.push_back(s2 + ".pdf");
      pdfs.push_back(s3 + ".pdf");
    }
    delete hj;
    delete ho;
  }
  // one PDF with every page at its own size (a ROOT multi-page PDF takes the first canvas's size)
  std::string cmd = Form("gs -q -dNOPAUSE -dBATCH -sDEVICE=pdfwrite -dUseCropBox -sOutputFile=%s/event_displays.pdf", outdir);
  for (auto &p : pdfs) cmd += " " + p;
  if (gSystem->Exec(cmd.c_str()) != 0) printf("merging the PDFs with ghostscript failed\n");
}
