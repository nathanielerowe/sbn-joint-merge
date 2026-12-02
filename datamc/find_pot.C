// find_pot.C -- where does a ROOT file keep its exposure? Lists every object whose name, or (for
// trees) whose branch names, contain "pot" (any capitalisation), with its value:
//   histogram      -> integral and entries (a POT histogram usually holds the POT as its integral)
//   tree           -> the sum over all entries of each POT-like branch (e.g. per-subrun POT)
//   TParameter     -> its value;  TVectorD -> sum of its elements;  TNamed / TObjString -> its text
//
//   root -l -b -q 'find_pot.C("/flare/neutrinoGPU/nupur/spineosc_analysis/work/sbnd_run1_data.root")'
#include "TFile.h"
#include "TDirectory.h"
#include "TKey.h"
#include "TH1.h"
#include "TTree.h"
#include "TBranch.h"
#include "TLeaf.h"
#include "TTreeFormula.h"
#include "TParameter.h"
#include "TVectorD.h"
#include "TNamed.h"
#include "TObjString.h"
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <string>

static bool potlike(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(), ::tolower);
    return s.find("pot") != std::string::npos;
}

static int n_found = 0;

static void tree_pot(TTree* t, const std::string& path) {
    for (auto* o : *t->GetListOfLeaves()) {
        auto* l = (TLeaf*)o;
        std::string b = l->GetBranch()->GetName();
        if (!potlike(b) && !potlike(l->GetName())) continue;
        TTreeFormula f("f", l->GetBranch()->GetName(), t);
        if (!f.GetNdim()) continue;
        double sum = 0; long n = 0;
        for (Long64_t e = 0; e < t->GetEntries(); ++e) {
            t->LoadTree(e);
            for (int i = 0, k = f.GetNdata(); i < k; ++i) { sum += f.EvalInstance(i); ++n; }
        }
        printf("  TREE   %-50s branch %-24s sum %.6g  (%lld entries)\n", path.c_str(), b.c_str(), sum, t->GetEntries());
        ++n_found;
    }
}

static void walk(TDirectory* d, const std::string& prefix) {
    for (auto* ko : *d->GetListOfKeys()) {
        auto* k = (TKey*)ko;
        std::string name = k->GetName(), cls = k->GetClassName(), path = prefix + name;
        if (k->ReadObj() == nullptr) continue;
        TObject* o = k->ReadObj();
        if (o->InheritsFrom(TDirectory::Class())) { walk((TDirectory*)o, path + "/"); continue; }
        if (o->InheritsFrom(TTree::Class())) {
            tree_pot((TTree*)o, path);                       // POT-like branches of any tree
            continue;
        }
        if (!potlike(name)) continue;
        ++n_found;
        if (o->InheritsFrom(TH1::Class())) {
            auto* h = (TH1*)o;
            printf("  HIST   %-50s integral %.6g  entries %.0f  (%s)\n", path.c_str(), h->Integral(0, h->GetNbinsX() + 1), h->GetEntries(), cls.c_str());
        } else if (o->InheritsFrom("TParameter<double>")) {
            printf("  PARAM  %-50s value %.6g\n", path.c_str(), ((TParameter<double>*)o)->GetVal());
        } else if (o->InheritsFrom("TParameter<float>")) {
            printf("  PARAM  %-50s value %.6g\n", path.c_str(), ((TParameter<float>*)o)->GetVal());
        } else if (o->InheritsFrom(TVectorD::Class())) {
            auto* v = (TVectorD*)o;
            printf("  VECTOR %-50s sum %.6g  (%d elements)\n", path.c_str(), v->Sum(), v->GetNrows());
        } else if (o->InheritsFrom(TObjString::Class())) {
            printf("  STRING %-50s \"%s\"\n", path.c_str(), ((TObjString*)o)->GetString().Data());
        } else if (o->InheritsFrom(TNamed::Class())) {
            printf("  NAMED  %-50s title \"%s\"  (%s)\n", path.c_str(), o->GetTitle(), cls.c_str());
        } else {
            printf("  OTHER  %-50s (%s)\n", path.c_str(), cls.c_str());
        }
    }
}

void find_pot(const char* fn) {
    TFile* f = TFile::Open(fn);
    if (!f || f->IsZombie()) { printf("ERROR: cannot open %s\n", fn); return; }
    printf("%s:\n", fn);
    walk(f, "");
    if (!n_found) printf("  no POT-like object or branch found\n");
}
