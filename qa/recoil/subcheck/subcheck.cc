// subcheck.cc -- compare thermal-momentum subtraction schemes on the SAME JEWEL recoil events.
//
// Input: a JEWEL HepMC file generated with KEEPRECOILS T, WRITESCATCEN T, WRITEDUMMIES T
// (config medium_recoil_scat): final-state particles (status 1), scattering centres before the
// interaction = thermal momenta (status 3), and one dummy per scattering centre (status 1,
// pid 111, mass 0, E = 1e-6) pointing along it.
//
// Variants (leading anti-kT R=0.4 jet within |eta| < 0.7, as qa/jewel/jetqa):
//   none     no subtraction
//   4mom     4MomSub (arXiv:1707.01539): cluster particles + dummies; from each jet subtract the
//            four-momenta of the scattering centres whose dummy is in the jet
//   cs10     event-wide constituent subtraction, dRmax 1.0, leftover thermal momenta kept as
//            pions, energies reset from the particle mass = what DOSUBTRACTION T / RSUB 1 /
//            PUTONSHELL 1 does in the (patched) production binary
//   cs10nl   same, leftover thermal momenta dropped
//   cs05     dRmax 0.5 (the value used in arXiv:2207.14814), leftovers kept
//   cs05nl   dRmax 0.5, leftovers dropped
//
// Histograms w_<variant>_lead_pt (JEWEL weight) and u_ (unweighted), binned as jetqa's lead_pt;
// <variant>_dpt = leading-jet pT minus the 4MomSub pT of the same event (events with a 4MomSub
// leading jet > 20 GeV). counts: [0] events read, [1] sum of weights.
//
// Usage: subcheck <in.hepmc> <out.root> [max_events]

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

double leadPt(const std::vector<fastjet::PseudoJet>& parts, const fastjet::JetDefinition& jd) {
    fastjet::ClusterSequence cs(parts, jd);
    double best = 0;
    for (auto& j : cs.inclusive_jets(5.0)) if (std::fabs(j.eta()) < ETAMAX) best = std::max(best, j.pt());
    return best;
}
} // namespace

int main(int argc, char** argv) {
    if (argc < 3) { std::cerr << "usage: " << argv[0] << " <in.hepmc> <out.root> [max_events]\n"; return 1; }
    const long maxEvents = argc > 3 ? std::atol(argv[3]) : -1;
    const bool debug = std::getenv("SUBCHECK_DEBUG");
    TFile out(argv[2], "RECREATE");
    const std::vector<std::string> V = {"none", "4mom", "cs10", "cs10nl", "cs05", "cs05nl"};
    std::map<std::string, TH1D*> hw, hu, hd;
    for (auto& v : V) {
        hw[v] = new TH1D(("w_" + v + "_lead_pt").c_str(), ";leading jet p_{T} [GeV]", 40, 0, 80);
        hu[v] = new TH1D(("u_" + v + "_lead_pt").c_str(), ";leading jet p_{T} [GeV]", 40, 0, 80);
        hd[v] = new TH1D((v + "_dpt").c_str(), ";leading jet p_{T} - 4MomSub p_{T} [GeV]", 200, -20, 20);
        hw[v]->Sumw2(); hu[v]->Sumw2();
    }
    TH1D* counts = new TH1D("counts", "events read, sum of weights", 2, 0, 2);
    TH1D* misc = new TH1D("misc", "sums over events: nscat, ndummy, dummies in jets unmatched, nleft10, ptleft10, nleft05, ptleft05, thermal pT |y|<1.1", 8, 0, 8);

    fastjet::JetDefinition jd(fastjet::antikt_algorithm, R);
    fastjet::ClusterSequence::set_fastjet_banner_stream(nullptr);
    std::ifstream in(argv[1]);
    if (!in) { std::cerr << "cannot open " << argv[1] << "\n"; return 1; }

    std::vector<Part> fin, th, dum;
    double weight = 1;
    long nRead = 0; double sw = 0;
    bool inEvent = false;

    auto process = [&]() {
        if (!inEvent) return;
        nRead++; sw += weight;
        std::map<std::string, double> lp;
        // none
        std::vector<fastjet::PseudoJet> pj;
        for (auto& p : fin) pj.emplace_back(p.px, p.py, p.pz, p.e);
        lp["none"] = leadPt(pj, jd);
        // 4MomSub: particles + dummies; dummy i <-> scattering centre i (checked by direction)
        {
            std::vector<fastjet::PseudoJet> pd = pj;
            for (auto& x : pd) x.set_user_index(-1);
            for (size_t i = 0; i < dum.size(); ++i) {
                fastjet::PseudoJet g(dum[i].px, dum[i].py, dum[i].pz, dum[i].e);
                g.set_user_index((int) i);
                pd.push_back(g);
            }
            fastjet::ClusterSequence cs(pd, jd);
            double best = 0;
            for (auto& j : cs.inclusive_jets(5.0)) {
                fastjet::PseudoJet sub(0, 0, 0, 0);
                for (auto& c : j.constituents()) {
                    const int k = c.user_index();
                    if (k < 0) continue;
                    int match = -1;
                    if (k < (int) th.size()) {
                        fastjet::PseudoJet t(th[k].px, th[k].py, th[k].pz, th[k].e);
                        if (std::hypot(t.eta() - c.eta(), t.delta_phi_to(c)) < 1e-5) match = k;
                    }
                    if (match < 0)
                        for (size_t q = 0; q < th.size() && match < 0; ++q) {
                            fastjet::PseudoJet t(th[q].px, th[q].py, th[q].pz, th[q].e);
                            if (std::hypot(t.eta() - c.eta(), t.delta_phi_to(c)) < 1e-5) match = (int) q;
                        }
                    if (match < 0) { misc->Fill(2.5); continue; }
                    sub += fastjet::PseudoJet(th[match].px, th[match].py, th[match].pz, th[match].e);
                }
                fastjet::PseudoJet s = j - sub;
                if (s.e() > 0 && std::fabs(s.eta()) < ETAMAX) best = std::max(best, s.pt());
            }
            lp["4mom"] = best;
        }
        int n10, n05; double p10, p05;
        lp["cs10"] = leadPt(constSub(fin, th, 1.0, true, &n10, &p10), jd);
        lp["cs10nl"] = leadPt(constSub(fin, th, 1.0, false), jd);
        lp["cs05"] = leadPt(constSub(fin, th, 0.5, true, &n05, &p05), jd);
        lp["cs05nl"] = leadPt(constSub(fin, th, 0.5, false), jd);
        if (debug && nRead <= 4) {
            auto v = constSub(fin, th, 1.0, true);
            double s = 0; for (auto& x : v) s += x.pt();
            std::cout << "event " << nRead << ": fin " << fin.size() << " th " << th.size() << " dum " << dum.size()
                      << " | cs10: " << v.size() << " particles, sum pT " << s << " | lead pT none/4mom/cs10/cs05 "
                      << lp["none"] << " " << lp["4mom"] << " " << lp["cs10"] << " " << lp["cs05"] << "\n";
        }
        misc->Fill(0.5, th.size()); misc->Fill(1.5, dum.size());
        misc->Fill(3.5, n10); misc->Fill(4.5, p10); misc->Fill(5.5, n05); misc->Fill(6.5, p05);
        for (auto& t : th) {
            CS c;
            if (toCS(t, c) && std::fabs(c.y) < 1.1) misc->Fill(7.5, c.pt);
        }
        for (auto& v : V) {
            if (lp[v] > 0) { hw[v]->Fill(lp[v], weight); hu[v]->Fill(lp[v]); }
            if (lp["4mom"] > 20) hd[v]->Fill(lp[v] - lp["4mom"]);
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
