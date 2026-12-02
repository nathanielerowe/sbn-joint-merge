// check_ovl.C -- how much did the wrong _ovl friend change things for one MCFile tree?
//
// Before the build_combined.py fix, an MCFile whose file also holds another MCFile tree got that
// tree's _ovl friend too, and ROOT read the unqualified ovl_* branches from whichever came FIRST.
// This compares, entry by entry, the tree's own flags with the ones it actually got.
//
//   root -l -b -q 'check_ovl.C("<merged>/icarus_run4_cvmc.root", "events/icarus_run4/selected_nonmatched", "events/icarus_offbeam_run4/selected")'
//
// arg 2: the MCFile tree to check; arg 3: the tree whose _ovl was listed first in its friends.
#include "TChain.h"
#include "TTreeFormula.h"
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <tuple>

void check_ovl(const char* file, const char* tree, const char* other) {
    // "as run": the chain PROfit built from the old XML -- both _ovl friends, unaliased, the other
    // tree's first, unqualified branch names (ROOT then reads the first friend; past its end it
    // keeps returning its last entry). "correct": only the tree's own _ovl.
    const std::string ownn = std::string(tree) + "_ovl", wrongn = std::string(other) + "_ovl";
    TChain run(tree), rw(wrongn.c_str()), ro(ownn.c_str()), ok(tree), oo(ownn.c_str());
    for (auto* c : {&run, &rw, &ro, &ok, &oo}) c->Add(file);
    run.AddFriend(&rw); run.AddFriend(&ro);
    ok.AddFriend(&oo);
    const Long64_t n = ok.GetEntries(), nw = rw.GetEntries();
    TTreeFormula sel("sel", "ovl_spine > 0", &ok), go("go", "ovl_gump", &ok), io("io", "ovl_id", &ok), fs("fs", "ovl_spine", &ok),
                 gw("gw", "ovl_gump", &run), iw("iw", "ovl_id", &run);
    const char* rn = ok.GetBranch("Run") ? "Run" : "run";
    const char* ev = ok.GetBranch("Event") ? "Event" : "event";
    TTreeFormula fr("fr", rn, &ok), fe("fe", ev, &ok);
    Long64_t s = 0, s_past = 0, veto_ok = 0, veto_bug = 0, both = 0, id_diff = 0;
    std::map<std::tuple<long, long, long, int>, int> keys;      // (run, event, wrong ovl_id, SPINE channel)
    for (Long64_t e = 0; e < n; ++e) {
        ok.LoadTree(e); run.LoadTree(e);
        for (auto* f : {&sel, &go, &gw, &io, &iw, &fr, &fe, &fs}) f->GetNdata();
        // PROfit evaluates the weight (and so the veto) on EVERY entry; a friend's value is read lazily,
        // so past its end the stale value is the last one read -- read here in the same pattern
        const double gw_e = gw.EvalInstance(0), iw_e = iw.EvalInstance(0);
        if (sel.EvalInstance(0) == 0) continue;                   // not selected by SPINE: no effect at all
        ++s;
        if (e >= nw) ++s_past;
        const bool vo = go.EvalInstance(0) != 0, vb = gw_e != 0;
        veto_ok += vo; veto_bug += vb; both += vo && vb;
        id_diff += io.EvalInstance(0) != iw_e;
        const int ch = (int)fs.EvalInstance(0);
        for (int c : {1, 2}) if (ch & c) ++keys[{(long)fr.EvalInstance(0), (long)fe.EvalInstance(0), (long)iw_e, c}];
    }
    long dup = 0;
    for (auto& kv : keys) dup += kv.second > 1;
    printf("%s\n  entries: %lld (its own _ovl) vs %lld (the wrong _ovl)\n", tree, n, nw);
    printf("  selected by SPINE: %lld, of which %lld lie past the end of the wrong _ovl (they all got its LAST entry)\n", s, s_past);
    printf("  _gumplemain veto (ovl_gump != 0):  correct %lld,  as run %lld,  in both %lld\n", veto_ok, veto_bug, both);
    printf("    -> SPINE entries kept: correct %lld, as run %lld (%+.1f%%); wrongly dropped %lld, wrongly kept %lld\n",
           s - veto_ok, s - veto_bug, s - veto_ok ? 100.0 * (veto_ok - veto_bug) / (s - veto_ok) : 0.0,
           veto_bug - both, veto_ok - both);
    printf("  _correlated: %lld selected entries carried a wrong ovl_id; %lld of the %lld true Gumple overlaps lost their pairing\n",
           id_diff, veto_ok, veto_ok);
    printf("    duplicate (run, event, ovl_id) keys in one channel: %ld%s\n", dup,
           dup ? "  (PROfit would have stopped with 'overlap key is not unique per interaction')" : "");
}

#ifndef __CLING__
int main(int argc, char** argv) { if (argc == 4) check_ovl(argv[1], argv[2], argv[3]); return 0; }
#endif
