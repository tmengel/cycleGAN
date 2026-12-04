// split_by_class.C -- splits one chunk of a v3 sample into its qq / qg / gg hard-process classes.
//
//   root -b -q 'split_by_class.C+("<tag dir>", "vacuum_hijing", 1000, <chunk>, 1000, "<labels.root>", "<outdir>")'
//
// sample is one of vacuum, medium, vacuum_hijing, medium_hijing; the labels are those of the JEWEL
// sample (vacuum or medium; an overlay image is its JEWEL event plus a HIJING background). Chunk c
// covers segments [c*chunkSize, (c+1)*chunkSize). For each class it writes
//   <outdir>/<sample>/<cls>/images_<sample>_<cls>-<chunk>.root   the TH2D images, original names
//   <outdir>/<sample>/<cls>/trees_<sample>_<cls>-<chunk>.root    towertree/jettree/globaltree
//                                                                (vacuum and medium only)
// with, in each file, a TTree "labels" (branches of make_labels.C) whose entry i belongs to the
// i-th image (key order) and to entry i of the trees; overlay image files also get "hijing_map"
// (entry i = the background of image i; its global_event is checked against the label). Segments whose image file does not exist (the overlays
// stop at 985,791 events) are skipped; any other inconsistency aborts.

#include <TChain.h>
#include <TFile.h>
#include <TH2.h>
#include <TKey.h>
#include <TSystem.h>
#include <TTree.h>

#include <cstdio>
#include <memory>
#include <string>
#include <vector>

void split_by_class(const char *tag, const char *sample, int run, int chunk, int chunkSize, const char *labelsFile,
                    const char *outdir)
{
  const char *CLS[3] = {"qq", "qg", "gg"};
  std::string s(sample);
  bool overlay = s.find("_hijing") != std::string::npos;
  std::string jewel = overlay ? s.substr(0, s.find("_hijing")) : s;
  long seg0 = (long) chunk * chunkSize, seg1 = seg0 + chunkSize;

  // labels of this chunk's segments
  TFile flab(labelsFile);
  TTree *lab = (TTree *) flab.Get("labels");
  int lseg, levt, lcls;
  long long lgev;
  long mgev = -1;  // hijing_map stores it as Long_t (/G)
  lab->SetBranchAddress("global_event", &lgev);
  lab->SetBranchAddress("seg", &lseg);
  lab->SetBranchAddress("evt", &levt);
  lab->SetBranchAddress("cls", &lcls);
  std::vector<long long> first;  // label entry of each segment's evt 0, relative to seg0
  std::vector<int> nevt;
  long long nlab = lab->GetEntries();
  first.assign(chunkSize, -1);
  nevt.assign(chunkSize, 0);
  for (long long i = 0; i < nlab; ++i)
  {
    lab->GetEntry(i);
    if (lseg < seg0 || lseg >= seg1) continue;
    if (levt == 0) first[lseg - seg0] = i;
    ++nevt[lseg - seg0];
  }

  // outputs
  std::unique_ptr<TFile> fimg[3], ftree[3];
  TTree *olab[3] = {nullptr, nullptr, nullptr}, *omap[3] = {nullptr, nullptr, nullptr};
  TTree *otree[3][3] = {{nullptr}};
  const char *TREES[3] = {"towertree", "jettree", "globaltree"};
  bool withTrees = !overlay;

  TChain chains[3] = {TChain("towertree"), TChain("jettree"), TChain("globaltree")};
  TChain hmap("hijing_map");
  std::vector<long> segsDone;
  for (long sg = seg0; sg < seg1; ++sg)
  {
    if (first[sg - seg0] < 0) continue;  // past the end of the sample
    std::string img = Form("%s/images/%s/images_%s-%010d-%06ld.root", tag, sample, sample, run, sg);
    if (gSystem->AccessPathName(img.c_str()))
    {
      if (overlay) continue;
      printf("ERROR: missing %s\n", img.c_str());
      return;
    }
    segsDone.push_back(sg);
    if (withTrees)
      for (auto &c : chains) c.Add(Form("%s/trees/%s/trees_%s-%010d-%06ld.root", tag, jewel.c_str(), jewel.c_str(), run, sg));
    if (overlay) hmap.Add(img.c_str());
  }
  if (segsDone.empty())
  {
    printf("%s chunk %d: no segments\n", sample, chunk);
    return;
  }

  for (int c = 0; c < 3; ++c)
  {
    std::string dir = Form("%s/%s/%s", outdir, sample, CLS[c]);
    gSystem->mkdir(dir.c_str(), true);
    fimg[c].reset(TFile::Open(Form("%s/images_%s_%s-%03d.root", dir.c_str(), sample, CLS[c], chunk), "RECREATE"));
    olab[c] = lab->CloneTree(0);
    olab[c]->SetDirectory(fimg[c].get());
    if (overlay)
    {
      if (c == 0) hmap.SetBranchAddress("global_event", &mgev);
      omap[c] = hmap.CloneTree(0);
      omap[c]->SetDirectory(fimg[c].get());
    }
    if (withTrees)
    {
      ftree[c].reset(TFile::Open(Form("%s/trees_%s_%s-%03d.root", dir.c_str(), sample, CLS[c], chunk), "RECREATE"));
      for (int k = 0; k < 3; ++k)
      {
        otree[c][k] = chains[k].CloneTree(0);
        otree[c][k]->SetDirectory(ftree[c].get());
      }
    }
  }

  long long chainEntry = 0, nout[3] = {0, 0, 0};
  for (long sg : segsDone)
  {
    long k0 = sg - seg0;
    TFile fi(Form("%s/images/%s/images_%s-%010d-%06ld.root", tag, sample, sample, run, sg));
    // an overlay file holds fewer images than the segment has events only where the HIJING
    // backgrounds run out (the last overlay segment); its hijing_map says how many
    int nimg = nevt[k0];
    if (overlay)
    {
      TTree *m = (TTree *) fi.Get("hijing_map");
      if (!m || m->GetEntries() > nimg)
      {
        printf("ERROR: bad hijing_map in segment %ld\n", sg);
        return;
      }
      if (m->GetEntries() < nimg) printf("segment %ld: %lld of %d events overlaid\n", sg, m->GetEntries(), nimg);
      nimg = m->GetEntries();
    }
    for (int e = 0; e < nimg; ++e)
    {
      lab->GetEntry(first[k0] + e);
      if (lseg != sg || levt != e)
      {
        printf("ERROR: labels out of order at segment %ld event %d\n", sg, e);
        return;
      }
      TH2 *h = (TH2 *) fi.Get(Form("h_eta_phi_cent0_file%ld_evt%d", sg, e));
      if (!h)
      {
        printf("ERROR: no image %d in segment %ld\n", e, sg);
        return;
      }
      int c = lcls;
      fimg[c]->cd();
      h->SetDirectory(fimg[c].get());
      h->Write();
      delete h;
      olab[c]->Fill();
      if (overlay)
      {
        if (hmap.GetEntry(chainEntry) <= 0)
        {
          printf("ERROR: hijing_map short in segment %ld\n", sg);
          return;
        }
        if (mgev != lgev)
        {
          printf("ERROR: hijing_map global_event %ld != label %lld (segment %ld)\n", mgev, lgev, sg);
          return;
        }
        omap[c]->Fill();
      }
      if (withTrees)
        for (int k = 0; k < 3; ++k)
        {
          if (chains[k].GetEntry(chainEntry) <= 0)
          {
            printf("ERROR: %s short in segment %ld\n", TREES[k], sg);
            return;
          }
          otree[c][k]->Fill();
        }
      ++chainEntry;
      ++nout[c];
    }
  }
  // every tree must have been used up exactly
  if (withTrees)
    for (int k = 0; k < 3; ++k)
      if (chains[k].GetEntries() != chainEntry)
      {
        printf("ERROR: %s has %lld entries, labels %lld\n", TREES[k], chains[k].GetEntries(), chainEntry);
        return;
      }
  if (overlay && hmap.GetEntries() != chainEntry)
  {
    printf("ERROR: hijing_map has %lld entries, labels %lld\n", hmap.GetEntries(), chainEntry);
    return;
  }

  for (int c = 0; c < 3; ++c)
  {
    fimg[c]->cd();
    olab[c]->Write();
    if (omap[c]) omap[c]->Write();
    fimg[c]->Close();
    if (ftree[c])
    {
      ftree[c]->cd();
      for (int k = 0; k < 3; ++k) otree[c][k]->Write();
      ftree[c]->Close();
    }
  }
  printf("%s chunk %d: %zu segments, %lld events: qq %lld, qg %lld, gg %lld\nSPLIT OK\n", sample, chunk,
         segsDone.size(), chainEntry, nout[0], nout[1], nout[2]);
}
