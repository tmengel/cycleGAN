// make_labels.C -- per-event hard-process labels of a v3 sample, aligned with its trees and images.
//
//   root -b -q 'make_labels.C+("vacuum", "<hardproc dir>", "<pass1_jobs.list>", "labels_vacuum.root")'
//
// <hardproc dir>/hardproc_<sample>_<njob>.dat (njob = 1, 2, ...; from run_hardproc.sh) hold one
// line per event of the JEWEL production file <sample>_<njob>.hepmc. pass1_jobs.list
// ("segment hepmc skip nevents") splits those files, in order, into the simulation segments, so
// line n of the concatenated hardproc files is global event n, i.e. entry `evt` of tree/image
// file `seg`. Every count is cross-checked; any mismatch aborts.
//
// Output TTree "labels", one entry per global event:
//   global_event, seg, evt        position in the sample (tree/image file seg, entry evt)
//   cls                           initial state: 0 = qq (quarks/antiquarks), 1 = qg, 2 = gg
//   subproc                       PYTHIA MSTI(1): 11 qq->qq, 12 qqbar->q'qbar', 13 qqbar->gg,
//                                 28 qg->qg, 53 gg->qqbar, 68 gg->gg
//   in1, in2, out1, out2          PDG ids of the incoming / outgoing partons (21 = gluon)
//   pthat, weight                 PYTHIA pT-hat [GeV] and the event weight (= HepMC weight)
//   p1_pt/eta/phi, p2_pt/eta/phi  outgoing partons (flavours out1, out2) in the lab frame,
//                                 before showering (they carry the initial-state kT, so p1_pt is
//                                 not exactly pthat)

#include <TFile.h>
#include <TTree.h>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

struct HP
{
  int subproc, in1, in2, out1, out2;
  double pthat, weight;
  float p1[3], p2[3];
};

void make_labels(const char *sample, const char *hpdir, const char *jobslist, const char *out)
{
  // pass1 segments, in order
  struct Seg { long seg; std::string file; long skip, n; };
  std::vector<Seg> segs;
  {
    std::ifstream in(jobslist);
    Seg s;
    while (in >> s.seg >> s.file >> s.skip >> s.n) segs.push_back(s);
  }
  printf("%zu segments in %s\n", segs.size(), jobslist);

  TFile fout(out, "RECREATE");
  TTree t("labels", Form("hard-process labels of the v3 %s sample", sample));
  long long gev;
  int seg, evt, cls;
  HP h;
  t.Branch("global_event", &gev);
  t.Branch("seg", &seg);
  t.Branch("evt", &evt);
  t.Branch("cls", &cls);
  t.Branch("subproc", &h.subproc);
  t.Branch("in1", &h.in1);
  t.Branch("in2", &h.in2);
  t.Branch("out1", &h.out1);
  t.Branch("out2", &h.out2);
  t.Branch("pthat", &h.pthat);
  t.Branch("weight", &h.weight);
  t.Branch("p1_pt", &h.p1[0]);
  t.Branch("p1_eta", &h.p1[1]);
  t.Branch("p1_phi", &h.p1[2]);
  t.Branch("p2_pt", &h.p2[0]);
  t.Branch("p2_eta", &h.p2[1]);
  t.Branch("p2_phi", &h.p2[2]);

  std::string curfile;
  std::ifstream hp;
  long nread = 0, nextskip = 0;
  long long ncls[3] = {0, 0, 0};
  gev = 0;
  for (auto &s : segs)
  {
    if (s.file != curfile)
    {
      if (hp.is_open())
      {
        std::string extra;
        if (std::getline(hp, extra) && !extra.empty())
        {
          printf("ERROR: %s has more events than the segments use\n", curfile.c_str());
          return;
        }
      }
      curfile = s.file;
      // .../raw/<sample>_<njob>.hepmc -> <hpdir>/hardproc_<sample>_<njob>.dat
      std::string base = curfile.substr(curfile.rfind('/') + 1);
      base = base.substr(0, base.rfind('.'));
      std::string hpf = std::string(hpdir) + "/hardproc_" + base + ".dat";
      hp.close();
      hp.clear();
      hp.open(hpf);
      if (!hp)
      {
        printf("ERROR: cannot open %s\n", hpf.c_str());
        return;
      }
      nread = 0;
      nextskip = 0;
    }
    if (s.skip != nextskip)
    {
      printf("ERROR: segment %ld starts at %ld, expected %ld\n", s.seg, s.skip, nextskip);
      return;
    }
    nextskip = s.skip + s.n;
    for (long i = 0; i < s.n; ++i)
    {
      std::string line;
      if (!std::getline(hp, line))
      {
        printf("ERROR: %s ends early (segment %ld)\n", curfile.c_str(), s.seg);
        return;
      }
      long ngood;
      std::istringstream ls(line);
      ls >> ngood >> h.subproc >> h.in1 >> h.in2 >> h.out1 >> h.out2 >> h.pthat >> h.weight;
      int f1, f2;
      ls >> f1 >> f2 >> h.p1[0] >> h.p1[1] >> h.p1[2] >> h.p2[0] >> h.p2[1] >> h.p2[2];
      if (!ls || f1 != h.out1 || f2 != h.out2)
      {
        printf("ERROR: bad line %ld of the hardproc file for %s\n", nread + 1, curfile.c_str());
        return;
      }
      ++nread;
      seg = s.seg;
      evt = i;
      bool g1 = h.in1 == 21, g2 = h.in2 == 21;
      cls = (g1 && g2) ? 2 : (g1 || g2) ? 1 : 0;
      ++ncls[cls];
      t.Fill();
      ++gev;
    }
  }
  std::string extra;
  if (std::getline(hp, extra) && !extra.empty())
  {
    printf("ERROR: %s has more events than the segments use\n", curfile.c_str());
    return;
  }
  t.Write();
  fout.Close();
  printf("%s: %lld events labelled -> %s\n  qq %lld, qg %lld, gg %lld\n", sample, gev, out, ncls[0], ncls[1],
         ncls[2]);
}
