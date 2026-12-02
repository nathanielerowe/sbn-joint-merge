// knob_sign.C -- which way does a spline knob's +1 point move the weights, for neutrinos vs
// antineutrinos? For CoulombCCQE, GENIE's +1 sigma is a 20% STRONGER Coulomb potential, which
// raises the CCQE cross section for neutrinos (mu-) and lowers it for antineutrinos (mu+).
//
//   root -l -b -q 'knob_sign.C("<files>", "SelectedEvents", "multisigmaTree",
//                              "GENIEReWeight_SBN_v1_multisigma_CoulombCCQE", "true_pdg")'
//   SPINE: tree "events/sbnd_large/selected", friend "events/sbnd_large/selected_multisigmaTree",
//          and its true-neutrino PDG branch.
// Only entries the knob actually changes (|w(+1) - 1| > 1e-4) are counted.
#include "TChain.h"
#include "TTreeFormula.h"
#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <map>
#include <string>

void knob_sign(const char* files, const char* tree, const char* wfriend, const char* knob, const char* pdg = "true_pdg",
               double point = 1.0) {
    TChain t(tree), w(wfriend);
    t.Add(files); w.Add(files);
    t.AddFriend(&w);
    // count first: on a wildcard chain the first GetEntries() opens every file and leaves the LAST one
    // loaded, which would invalidate formulas built on the first
    const Long64_t nent = t.GetEntries();
    if (nent <= 0 || t.LoadTree(0) < 0) { printf("ERROR: cannot read %s\n", files); return; }
    TTreeFormula fw("fw", knob, &t), fs("fs", (std::string(knob) + "_sigma").c_str(), &t), fp("fp", pdg, &t);
    if (!fw.GetNdim() || !fs.GetNdim() || !fp.GetNdim()) { printf("ERROR: %s, its _sigma or %s not found\n", knob, pdg); return; }
    std::map<int, std::pair<long, long>> n;                   // pdg -> (w(+1) > 1, w(+1) < 1)
    long nopoint = 0;
    int cur = t.GetTreeNumber();
    for (Long64_t e = 0; e < nent; ++e) {
        t.LoadTree(e);
        if (t.GetTreeNumber() != cur) { cur = t.GetTreeNumber(); for (auto* f : {&fw, &fs, &fp}) f->UpdateFormulaLeaves(); }
        const int ns = fs.GetNdata(), nw = fw.GetNdata();
        fp.GetNdata();
        int k = -1;
        for (int i = 0; i < ns && i < nw; ++i) if (std::fabs(fs.EvalInstance(i) - point) < 1e-6) k = i;
        if (k < 0) { ++nopoint; continue; }
        const double x = fw.EvalInstance(k);
        if (std::fabs(x - 1) <= 1e-4) continue;
        auto& c = n[(int)fp.EvalInstance(0)];
        (x > 1 ? c.first : c.second)++;
    }
    printf("%s at knob %+g, %s : %s\n", knob, point, tree, files);
    for (auto& [p, c] : n)
        printf("  %s = %6d: weight > 1 in %ld, < 1 in %ld entries (%.1f%% above 1)\n", pdg, p, c.first, c.second,
               100.0 * c.first / std::max(1L, c.first + c.second));
    if (nopoint) printf("  %ld entries have no knob point %+g\n", nopoint, point);
}

#ifndef __CLING__
#include <cstdlib>
int main(int argc, char** argv) {
    if (argc < 5) return 1;
    knob_sign(argv[1], argv[2], argv[3], argv[4], argc > 5 ? argv[5] : "true_pdg");
    return 0;
}
#endif
