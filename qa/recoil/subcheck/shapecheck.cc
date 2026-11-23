// shapecheck.cc -- does the leading-jet SHAPE depend on the thermal-momentum subtraction scheme?
//
// Input as subcheck.cc (medium_recoil_scat events: final particles, scattering centres, dummies).
// Schemes, all on the same events; leading anti-kT R=0.4 jet in |eta| < 0.7 with pT > 20 GeV after
// the scheme's own subtraction (observables as qa/jewel/jetqa, so they overlay its histograms):
//   none    no subtraction
//   cs10    event-wide constituent subtraction, dRmax 1.0, leftovers kept (= production sample)
//   cs05    event-wide constituent subtraction, dRmax 0.5, leftovers kept
//   jetcs   jet-wise constituent subtraction (arXiv:2207.14814 Sec. 4.1): cluster particles +
//           dummies; in each jet, subtract the thermal momenta whose dummy is in the jet from that
//           jet's own constituents (no distance cut, leftovers dropped). Same thermal momenta per
//           jet as 4MomSub, but applied to constituents, so shapes are defined.
// Histograms w_<scheme>_<obs> (JEWEL weight) and u_ (unweighted): lead_pt, girth, nconst, mass,
// profile (sum of z per dR bin), z. norm_<scheme>: [0] selected jets, [1] sum of weights.
//
// Usage: shapecheck <in.hepmc> <out.root> [max_events]

#include "fastjet/ClusterSequence.hh"

#include <TFile.h>
#include <TH1D.h>
#include <TProfile.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace {
const double R = 0.4, ETAMAX = 0.7;

struct Part { double px, py, pz, e, m; int id; };
struct CS { double pt, md, phi, y, m; };

double eventWeight(const std::string& line) {
    std::istringstream iss(line);
    std::string tag; long ival; double dval;
    iss >> tag >> ival >> ival >> dval >> dval >> dval >> ival >> ival >> ival >> ival >> ival;
    int n = 0; iss >> n;
    for (int i = 0; i < n; ++i) iss >> ival;
    iss >> n;
    double w = 1.0;
    if (n > 0) iss >> w;
    return w;
}

bool toCS(const Part& p, CS& c) {
    if (p.e - std::fabs(p.pz) <= 0.) return false;  // as subtraction.C
    const double pt = std::hypot(p.px, p.py), m2 = p.e * p.e - pt * pt - p.pz * p.pz;
    c.pt = pt;
    c.md = std::sqrt(std::max(0., m2 + pt * pt)) - pt;
    c.phi = std::atan2(p.py, p.px);
    c.y = 0.5 * std::log((p.e + p.pz) / (p.e - p.pz));
    c.m = p.m;
    return true;
}

// event-wide constituent subtraction as JEWEL 2.6.0 subtraction.C, then PUTONSHELL 1
std::vector<fastjet::PseudoJet> constSub(const std::vector<Part>& fin, const std::vector<Part>& th, double rmax,
                                         bool keepLeftover, int* nleft = nullptr, double* ptleft = nullptr) {
    std::vector<CS> P, T;
    CS c;
    for (auto& p : fin) if (toCS(p, c)) P.push_back(c);
    for (auto& t : th) if (toCS(t, c)) T.push_back(c);
    struct D { double dr; int i, j; };
    std::vector<D> d;
    d.reserve(P.size() * T.size() / 4 + 1);
    for (size_t i = 0; i < P.size(); ++i)
        for (size_t j = 0; j < T.size(); ++j) {
            double dphi = std::fabs(P[i].phi - T[j].phi);
            if (dphi > M_PI) dphi = 2 * M_PI - dphi;
            const double dr = std::hypot(dphi, P[i].y - T[j].y);
            if (dr <= rmax) d.push_back({dr, (int) i, (int) j});
        }
    std::sort(d.begin(), d.end(), [](const D& a, const D& b) { return a.dr < b.dr; });
    for (auto& x : d) {
        CS &p = P[x.i], &t = T[x.j];
        if (p.pt > t.pt) { p.pt -= t.pt; t.pt = 0; } else { t.pt -= p.pt; p.pt = 0; }
        if (p.md > t.md) { p.md -= t.md; t.md = 0; } else { t.md -= p.md; p.md = 0; }
    }
    std::vector<fastjet::PseudoJet> out;
    auto add = [&](const CS& q, double mass) {
        const double px = q.pt * std::cos(q.phi), py = q.pt * std::sin(q.phi), pz = (q.pt + q.md) * std::sinh(q.y);
        out.emplace_back(px, py, pz, std::sqrt(px * px + py * py + pz * pz + mass * mass));  // PUTONSHELL 1
    };
    for (auto& p : P) if (p.pt > 0) add(p, p.m);
    int nl = 0; double pl = 0;
    for (auto& t : T) if (t.pt > 0) { nl++; pl += t.pt; if (keepLeftover) add(t, 0.138); }
    if (nleft) *nleft = nl;
    if (ptleft) *ptleft = pl;
    return out;
}


struct Shape { double pt = 0, girth = 0, mass = 0; std::vector<std::pair<double, double>> zdr; };

Shape shapeOf(const std::vector<fastjet::PseudoJet>& cons) {
    Shape s;
    fastjet::PseudoJet j(0, 0, 0, 0);
    for (auto& c : cons) j += c;
    if (cons.empty() || j.pt() <= 0) return s;
    s.pt = j.pt(); s.mass = j.m2() > 0 ? j.m() : 0;
    for (auto& c : cons) {
        const double z = c.pt() / j.pt(), dr = c.delta_R(j);
        s.girth += z * dr;
        s.zdr.emplace_back(z, dr);
    }
    return s;
}
bool inAcc(const std::vector<fastjet::PseudoJet>& cons) {
    fastjet::PseudoJet j(0, 0, 0, 0);
    for (auto& c : cons) j += c;
    return j.e() > 0 && std::fabs(j.eta()) < ETAMAX;
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 3) { std::cerr << "usage: " << argv[0] << " <in.hepmc> <out.root> [max_events]\n"; return 1; }
    const long maxEvents = argc > 3 ? std::atol(argv[3]) : -1;
    TFile out(argv[2], "RECREATE");
    const std::vector<std::string> V = {"none", "cs10", "cs05", "jetcs"};
    struct H { TH1D *pt, *girth, *nconst, *mass, *profile, *z; };
    std::map<std::string, H> hw, hu;
    std::map<std::string, TH1D*> norm;
    for (auto& v : V) {
        for (int k = 0; k < 2; ++k) {
            const std::string p = std::string(k ? "u_" : "w_") + v + "_";
            H h{new TH1D((p + "lead_pt").c_str(), ";leading jet p_{T} [GeV]", 40, 0, 80),
                new TH1D((p + "girth").c_str(), ";leading jet girth g", 40, 0, 0.2),
                new TH1D((p + "nconst").c_str(), ";leading jet constituents", 50, 0, 50),
                new TH1D((p + "mass").c_str(), ";leading jet mass [GeV]", 40, 0, 20),
                new TH1D((p + "profile").c_str(), ";r;#sum p_{T}(r)/p_{T}^{jet}", 8, 0, 0.4),
                new TH1D((p + "z").c_str(), ";constituent z", 50, 0, 1)};
            for (TH1D* x : {h.pt, h.girth, h.nconst, h.mass, h.profile, h.z}) x->Sumw2();
            (k ? hu : hw)[v] = h;
        }
        norm[v] = new TH1D(("norm_" + v).c_str(), "selected jets, sum of weights", 2, 0, 2);
    }
    TH1D* counts = new TH1D("counts", "events read, sum of weights", 2, 0, 2);

    fastjet::JetDefinition jd(fastjet::antikt_algorithm, R);
    fastjet::ClusterSequence::set_fastjet_banner_stream(nullptr);
    std::ifstream in(argv[1]);
    if (!in) { std::cerr << "cannot open " << argv[1] << "\n"; return 1; }
    std::vector<Part> fin, th, dum;
    double weight = 1;
    long nRead = 0; double sw = 0;
    bool inEvent = false;

    auto fill = [&](const std::string& v, const Shape& s) {
        if (s.pt < 20) return;
        norm[v]->Fill(0.5); norm[v]->Fill(1.5, weight);
        for (int k = 0; k < 2; ++k) {
            H& h = (k ? hu : hw)[v];
            const double w = k ? 1.0 : weight;
            h.pt->Fill(s.pt, w); h.girth->Fill(s.girth, w); h.nconst->Fill(s.zdr.size(), w); h.mass->Fill(s.mass, w);
            for (auto& c : s.zdr) { h.profile->Fill(c.second, w * c.first); h.z->Fill(c.first, w); }
        }
    };
    // leading jet (|eta| < 0.7) of a particle list
    auto leading = [&](const std::vector<fastjet::PseudoJet>& parts) {
        fastjet::ClusterSequence cs(parts, jd);
        Shape best;
        for (auto& j : cs.inclusive_jets(5.0))
            if (std::fabs(j.eta()) < ETAMAX && j.pt() > best.pt) best = shapeOf(j.constituents());
        return best;
    };

    auto process = [&]() {
        if (!inEvent) return;
        nRead++; sw += weight;
        std::vector<fastjet::PseudoJet> pj;
        for (size_t i = 0; i < fin.size(); ++i) {
            pj.emplace_back(fin[i].px, fin[i].py, fin[i].pz, fin[i].e);
            pj.back().set_user_index((int) i);  // >= 0: particle index
        }
        fill("none", leading(pj));
        fill("cs10", leading(constSub(fin, th, 1.0, true)));
        fill("cs05", leading(constSub(fin, th, 0.5, true)));
        // jet-wise CS: dummies tagged with user_index -(k+1)
        {
            std::vector<fastjet::PseudoJet> pd = pj;
            for (size_t k = 0; k < dum.size() && k < th.size(); ++k) {
                fastjet::PseudoJet g(dum[k].px, dum[k].py, dum[k].pz, dum[k].e);
                g.set_user_index(-(int) k - 1);
                pd.push_back(g);
            }
            fastjet::ClusterSequence cs(pd, jd);
            Shape best;
            for (auto& j : cs.inclusive_jets(5.0)) {
                std::vector<Part> jp, jt;
                for (auto& c : j.constituents()) {
                    if (c.user_index() >= 0) jp.push_back(fin[c.user_index()]);
                    else jt.push_back(th[-c.user_index() - 1]);
                }
                auto sub = constSub(jp, jt, 10.0, false);
                if (sub.empty() || !inAcc(sub)) continue;
                Shape s = shapeOf(sub);
                if (s.pt > best.pt) best = s;
            }
            fill("jetcs", best);
        }
    };

    std::string line;
    while (std::getline(in, line)) {
        if (line.rfind("E ", 0) == 0) {
            process();
            if (maxEvents > 0 && nRead >= maxEvents) { inEvent = false; break; }
            fin.clear(); th.clear(); dum.clear();
            weight = eventWeight(line);
            inEvent = true;
            continue;
        }
        if (!inEvent || line.rfind("P ", 0) != 0) continue;
        std::istringstream iss(line);
        std::string t; long bc; Part p; int st;
        iss >> t >> bc >> p.id >> p.px >> p.py >> p.pz >> p.e >> p.m >> st;
        if (st == 3) th.push_back(p);
        else if (st == 1) {
            if (p.id == 111 && p.m == 0.0 && p.e < 1e-3) dum.push_back(p);
            else if (!(std::abs(p.id) >= 12 && std::abs(p.id) <= 16)) fin.push_back(p);
        }
    }
    process();
    counts->SetBinContent(1, nRead);
    counts->SetBinContent(2, sw);
    out.Write();
    std::cout << argv[1] << ": read " << nRead << " events\n";
    return 0;
}
