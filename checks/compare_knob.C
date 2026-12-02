// compare_knob.C -- one spline knob, Gumple vs SPINE, on the interactions the merge matched.
//
// Matched interactions share ovl_id in the merged files' _ovl trees. For a knob this prints both
// sides' knob points (_sigma) and weights for the first few matched pairs, and summarises over
// all matched pairs (up to max_pairs) and over the whole Gumple tree:
//   - how often the weights agree at the common knob points, and at the common NONZERO points
//     (what matters if PROfit inserts the CV at knob 0 for a grid without 0);
//   - whether Gumple's weight at knob 0 is exactly 1 (all entries, and the selected ones).
//
//   root -l -b -q 'compare_knob.C("<merged>/gumple/GUMP/FD/SBNDMCCV_*sbruce_fakedata.root",
//                                 "GENIEReWeight_SBN_v1_multisigma_DecayAngMEC",
//                                 "<merged>/spine/sbnd_run1_cvrw.root", "events/sbnd_large/selected")'
//
// Optional: SPINE knob name (default: same as Gumple's), pairs to print (5), max pairs checked
// (20000), Gumple weight friend ("multisigmaTree"), SPINE weight friend ("<tree>_multisigmaTree").
#include "TChain.h"
#include "TTreeFormula.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <string>
#include <unordered_map>
#include <vector>

static std::vector<double> vals(TTreeFormula& f) {
    std::vector<double> v(f.GetNdata());
    for (size_t k = 0; k < v.size(); ++k) v[k] = f.EvalInstance(k);
    return v;
}
static void show(const char* who, const std::vector<double>& s, const std::vector<double>& w) {
    printf("    %-7s points [", who);
    for (size_t k = 0; k < s.size(); ++k) printf("%s%g", k ? ", " : "", s[k]);
    printf("]  weights [");
    for (size_t k = 0; k < w.size(); ++k) printf("%s%.6g", k ? ", " : "", w[k]);
    printf("]\n");
}
// LoadTree, and re-attach the formulas' leaves when a chain moves on to its next file
static void load(TChain& c, Long64_t e, int& cur, std::initializer_list<TTreeFormula*> fs) {
    c.LoadTree(e);
    if (c.GetTreeNumber() != cur) { cur = c.GetTreeNumber(); for (auto* f : fs) f->UpdateFormulaLeaves(); }
}
static bool same(double a, double b) { return std::fabs(a - b) <= 1e-4 * std::max(1.0, std::fabs(b)); }

void compare_knob(const char* gfiles, const char* gknob, const char* sfile, const char* stree, const char* sknob = "",
                  int nprint = 5, long max_pairs = 20000, const char* gfriend = "multisigmaTree", const char* sfriend = "") {
    const std::string sk = *sknob ? sknob : gknob, sf = *sfriend ? sfriend : std::string(stree) + "_multisigmaTree";
    TChain g("SelectedEvents"), gw(gfriend), go("SelectedEvents_ovl");
    TChain s(stree), sw(sf.c_str()), so((std::string(stree) + "_ovl").c_str());
    for (auto* c : {&g, &gw, &go}) c->Add(gfiles);
    for (auto* c : {&s, &sw, &so}) c->Add(sfile);
    g.AddFriend(&gw); g.AddFriend(&go);
    s.AddFriend(&sw); s.AddFriend(&so);
    if (g.GetEntries() != gw.GetEntries() || s.GetEntries() != sw.GetEntries()) {
        printf("ERROR: weight friend not entry-aligned (%lld/%lld Gumple, %lld/%lld SPINE)\n",
               g.GetEntries(), gw.GetEntries(), s.GetEntries(), sw.GetEntries());
        return;
    }
    if (g.LoadTree(0) < 0 || s.LoadTree(0) < 0) { printf("ERROR: cannot read %s or %s\n", gfiles, sfile); return; }
    TTreeFormula gW("gW", gknob, &g), gS("gS", (std::string(gknob) + "_sigma").c_str(), &g),
                 gId("gId", "ovl_id", &g), gIn("gIn", "ovl_gump > 0", &g), gBoth("gBoth", "ovl_spine > 0", &g);
    TTreeFormula sW("sW", sk.c_str(), &s), sS("sS", (sk + "_sigma").c_str(), &s), sId("sId", "ovl_id", &s),
                 sBoth("sBoth", "ovl_gump > 0", &s);
    if (!gW.GetNdim() || !gS.GetNdim() || !sW.GetNdim() || !sS.GetNdim()) { printf("ERROR: knob or _sigma branch missing\n"); return; }

    int gcur = g.GetTreeNumber(), scur = s.GetTreeNumber();
    std::unordered_map<long, Long64_t> spine_of;              // ovl_id -> SPINE entry, matched entries only
    for (Long64_t e = 0; e < s.GetEntries(); ++e) {
        load(s, e, scur, {&sW, &sS, &sId, &sBoth}); sBoth.GetNdata(); sId.GetNdata();
        if (sBoth.EvalInstance(0) != 0) spine_of[(long)sId.EvalInstance(0)] = e;
    }
    long n0_all = 0, bad0_all = 0, n0_sel = 0, bad0_sel = 0, pairs = 0, agree_all = 0, agree_nz = 0, no_common = 0, no_nz = 0;
    long nontriv = 0, agree_nontriv = 0;                       // pairs where the knob changes some weight
    double maxdev0 = 0;
    std::vector<double> first_g, first_s;
    for (Long64_t e = 0; e < g.GetEntries(); ++e) {
        load(g, e, gcur, {&gW, &gS, &gId, &gIn, &gBoth});
        for (auto* f : {&gW, &gS, &gId, &gIn, &gBoth}) f->GetNdata();
        const auto gs = vals(gS), gwv = vals(gW);
        const bool sel = gIn.EvalInstance(0) != 0;
        for (size_t k = 0; k < gs.size() && k < gwv.size(); ++k)
            if (gs[k] == 0) {
                const double d = std::fabs(gwv[k] - 1);
                ++n0_all; bad0_all += d > 1e-6; maxdev0 = std::max(maxdev0, d);
                if (sel) { ++n0_sel; bad0_sel += d > 1e-6; }
            }
        if (!sel || gBoth.EvalInstance(0) == 0 || pairs >= max_pairs) continue;
        auto it = spine_of.find((long)gId.EvalInstance(0));
        if (it == spine_of.end()) continue;
        load(s, it->second, scur, {&sW, &sS, &sId, &sBoth}); sW.GetNdata(); sS.GetNdata();
        const auto ss = vals(sS), swv = vals(sW);
        bool all_ok = true, nz_ok = true, moves = false; int ncommon = 0, nnz = 0;
        for (size_t i = 0; i < ss.size() && i < swv.size(); ++i)
            for (size_t j = 0; j < gs.size() && j < gwv.size(); ++j)
                if (std::fabs(gs[j] - ss[i]) < 1e-6) {
                    ++ncommon; const bool ok = same(gwv[j], swv[i]); all_ok &= ok;
                    moves |= std::fabs(gwv[j] - 1) > 1e-4 || std::fabs(swv[i] - 1) > 1e-4;
                    if (ss[i] != 0) { ++nnz; nz_ok &= ok; }
                }
        ++pairs;
        if (!ncommon) ++no_common; else agree_all += all_ok;
        if (!nnz) ++no_nz; else agree_nz += nz_ok;
        if (moves) { ++nontriv; agree_nontriv += all_ok; }
        if (pairs <= nprint) {
            printf("  matched pair %ld: ovl_id %ld, Gumple entry %lld, SPINE entry %lld\n", pairs, (long)gId.EvalInstance(0), e, it->second);
            show("Gumple", gs, gwv); show("SPINE", ss, swv);
        }
    }
    printf("%s (Gumple) vs %s (SPINE), %ld matched pairs checked\n", gknob, sk.c_str(), pairs);
    printf("  agree at all common knob points:     %ld of %ld pairs with any common point\n", agree_all, pairs - no_common);
    printf("  agree at common NONZERO knob points: %ld of %ld pairs with one\n", agree_nz, pairs - no_nz);
    printf("  ... of which the knob changes a weight:  %ld of %ld agree%s\n", agree_nontriv, nontriv,
           nontriv ? "" : "  (no pair is affected: the agreement above says nothing about this knob)");
    if (n0_all)
        printf("  Gumple weight at knob 0 != 1: %ld of %ld entries (selected: %ld of %ld); largest |w-1| = %.3g\n",
               bad0_all, n0_all, bad0_sel, n0_sel, maxdev0);
    else
        printf("  Gumple has no knob point at 0\n");
}

#ifndef __CLING__
#include <cstdlib>
int main(int argc, char** argv) {
    if (argc < 5) return 1;
    compare_knob(argv[1], argv[2], argv[3], argv[4], argc > 5 ? argv[5] : "", argc > 6 ? atoi(argv[6]) : 5,
                 argc > 7 ? atol(argv[7]) : 20000, argc > 8 ? argv[8] : "multisigmaTree", argc > 9 ? argv[9] : "");
    return 0;
}
#endif
