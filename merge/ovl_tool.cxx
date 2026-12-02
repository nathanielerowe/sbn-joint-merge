// ovl_tool -- the compiled ROOT helper of make_overlap_friends.py: all of the merge's ROOT I/O
// (no PyROOT, no cling JIT). rootio.Tool compiles it on first use; by hand:
//   g++ -O2 -o ovl_tool ovl_tool.cxx $(root-config --cflags --libs)
// Usage: ovl_tool <request.txt> [<request2.txt> ...]  -- requests run in order in ONE process (ROOT
// starts once); the first error stops it. A request is a text file of "KEY<TAB>value" lines: CMD,
// OUT (the result file), VERBOSE, and the command's own keys (".." = repeatable):
//
//   names      FILE.. TREE FRIEND..                 entries, and every branch / leaf name of the chain
//   eval       FILE TREE FRIEND.. EXPR..            each expression at each entry, like PROfit
//   nuniv      FILE TREES.. BRANCH..                vector length (universes) of each branch
//   vecsmulti  FILE.. TREE FRIEND.. BRANCH.. ENTRY..  full weight vectors at the listed entries
//   cvcheck    FILE.. TREE FRIEND.. BRANCH..        is each spline's weight at knob 0 exactly 1?
//   write      FILE DIR NAME N IN BR..              <DIR>/<NAME>: Int_t branches from a raw int32 file
//   trunc      FILE TREE OUTTREE OLD.. NEW.. IDX.. SIGMA..   renamed / subset copies of weight vectors
//   import     FILE SRC SRCTREE OUTTREE MAINTREE    a tree of another file, copied in
//   unitdials  FILE TREE OUTTREE BR..               no-op dials (weight 1)
//
// A FRIEND is a tree in the chain's own files, or "file::tree" in another (single) file. The result
// formats are described above each command.
#include "TChain.h"
#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TBranch.h"
#include "TLeaf.h"
#include "TTreeFormula.h"
#include "TROOT.h"
#include "TError.h"
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <sstream>
#include <vector>

using strv = std::vector<std::string>;

// Logging to stderr, flushed every line so the last message survives a crash.
static int g_verbose = 0;
#define OLOG(lvl, msg) do { if (g_verbose >= (lvl)) { std::cerr << "    [ovl_tool] " << msg << std::endl; } } while (0)
struct Req {
    std::map<std::string, strv> kv;
    const std::string& one(const std::string& k) const {
        auto it = kv.find(k);
        if (it == kv.end() || it->second.empty()) throw std::runtime_error("request missing " + k);
        return it->second[0];
    }
    strv many(const std::string& k) const { auto it = kv.find(k); return it == kv.end() ? strv{} : it->second; }
    bool flag(const std::string& k) const { auto it = kv.find(k); return it != kv.end() && !it->second.empty() && it->second[0] == "1"; }
};

static Req read_req(const char* fn) {
    std::ifstream in(fn);
    if (!in) throw std::runtime_error(std::string("cannot read request ") + fn);
    Req r; std::string line;
    while (std::getline(in, line)) {
        auto t = line.find('\t');
        if (t == std::string::npos) continue;
        r.kv[line.substr(0, t)].push_back(line.substr(t + 1));
    }
    return r;
}

// Chain + friends; formulas must be destroyed before this. Destroys main, then friends.
struct OvlChain {
    TChain* main = nullptr;
    std::vector<TChain*> fr;
    OvlChain(const strv& files, const std::string& tree, const strv& friends) {
        OLOG(1, "building chain '" << tree << "' from " << files.size() << " file(s), " << friends.size() << " friend(s)");
        main = new TChain(tree.c_str());
        for (auto& f : files) {
            OLOG(2, "  add file " << f);
            if (main->Add(f.c_str(), 0) == 0) throw std::runtime_error("tree '" + tree + "' not found in " + f);
        }
        OLOG(1, "  main tree entries = " << main->GetEntries());
        for (auto& spec : friends) {
            // "tree" = in the main tree's files; "file::tree" = in another (single) file, e.g. SPINE's
            // reBruce trees in the *_fakedata_slim files, read before they are imported
            std::string t = spec, ffile;
            const auto sep = spec.find("::");
            if (sep != std::string::npos) { ffile = spec.substr(0, sep); t = spec.substr(sep + 2); }
            OLOG(1, "  friend '" << t << "'" << (ffile.empty() ? "" : " from " + ffile));
            auto* c = new TChain(t.c_str());
            if (!ffile.empty()) {
                if (c->Add(ffile.c_str(), 0) == 0) throw std::runtime_error("friend '" + t + "' not found in " + ffile);
            } else {
                for (auto& f : files)
                    if (c->Add(f.c_str(), 0) == 0) throw std::runtime_error("friend '" + t + "' not found in " + f);
            }
            if (c->GetEntries() != main->GetEntries())
                throw std::runtime_error("friend " + t + " has " + std::to_string(c->GetEntries()) + " entries, main tree " +
                                         tree + " has " + std::to_string(main->GetEntries()));
            OLOG(1, "    friend entries = " << c->GetEntries() << " (matches main)");
            main->AddFriend(c);
            fr.push_back(c);
        }
        if (main->GetEntries() > 0) {
            OLOG(2, "  LoadTree(0)");
            if (main->LoadTree(0) < 0) throw std::runtime_error("cannot load first entry of " + tree);
        }
        OLOG(2, "  chain ready");
    }
    ~OvlChain() {
        OLOG(2, "  deleting chain (main first, then friends)");
        delete main; for (auto* c : fr) delete c;
        OLOG(2, "  chain deleted");
    }
};

static void add_names(TTree* t, std::ostream& o) {
    if (!t) return;
    for (auto* x : *t->GetListOfLeaves()) o << "NAME\t" << x->GetName() << "\n";
    for (auto* x : *t->GetListOfBranches()) o << "NAME\t" << x->GetName() << "\n";
}

// Output: "N<TAB>entries", then "NAME<TAB>name" for every branch and leaf of the main tree and
// its friends (read from the first file if the chain has no entries).
static int cmd_names(const Req& r) {
    const strv files = r.many("FILE"), friends = r.many("FRIEND");
    const std::string tree = r.one("TREE");
    OvlChain c(files, tree, friends);
    std::ofstream o(r.one("OUT"));
    o << "N\t" << c.main->GetEntries() << "\n";
    if (c.main->GetTree()) {
        add_names(c.main->GetTree(), o);
        for (auto* f : c.fr) add_names(f->GetTree(), o);
    } else {
        // A chain with 0 entries never loads a tree, so it reports no branches even though
        // the (empty) tree has them. Read the branch list straight from the first file.
        OLOG(1, "  chain has no loaded tree (0 entries): reading branch names from " << files.at(0));
        std::unique_ptr<TFile> f(TFile::Open(files.at(0).c_str(), "READ"));
        if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + files.at(0));
        for (const auto& t : strv{tree}) add_names(dynamic_cast<TTree*>(f->Get(t.c_str())), o);
        for (const auto& t : friends) add_names(dynamic_cast<TTree*>(f->Get(t.c_str())), o);
    }
    return 0;
}

// One value per entry, exactly like PROfit: GetNdata() then EvalInstance(0).
// Output: raw little-endian doubles, expression-major (nexpr x nentries).
static int cmd_eval(const Req& r) {
    OvlChain c(r.many("FILE"), r.one("TREE"), r.many("FRIEND"));
    const strv exprs = r.many("EXPR");
    const Long64_t n = c.main->GetEntries();
    std::vector<std::vector<double>> out(exprs.size(), std::vector<double>(n, 0.0));
    if (n > 0) {
        std::vector<std::unique_ptr<TTreeFormula>> fs;
        for (size_t i = 0; i < exprs.size(); ++i) {
            OLOG(2, "  compiling formula " << i << ": " << exprs[i]);
            fs.emplace_back(new TTreeFormula(Form("ovl_f%zu", i), exprs[i].c_str(), c.main));
            if (fs.back()->GetNdim() == 0) throw std::runtime_error("TTreeFormula failed to compile: " + exprs[i]);
        }
        OLOG(1, "  compiled " << fs.size() << " formula(s); looping over " << n << " entries");
        int cur = c.main->GetTreeNumber();
        for (Long64_t i = 0; i < n; ++i) {
            if (c.main->LoadTree(i) < 0) throw std::runtime_error("LoadTree failed at entry " + std::to_string(i));
            if (c.main->GetTreeNumber() != cur) {
                cur = c.main->GetTreeNumber();
                OLOG(1, "  entry " << i << ": switched to file #" << cur << " " << c.main->GetFile()->GetName());
                for (auto& f : fs) f->UpdateFormulaLeaves();
            }
            for (size_t j = 0; j < fs.size(); ++j) { fs[j]->GetNdata(); out[j][i] = fs[j]->EvalInstance(0); }
            if (i > 0 && i % 1000000 == 0) OLOG(1, "  ... " << i << " / " << n);
        }
        OLOG(2, "  loop done, deleting formulas");
    }
    std::ofstream o(r.one("OUT"), std::ios::binary);
    for (auto& v : out) o.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(double));
    OLOG(1, "  wrote " << exprs.size() << " x " << n << " values to " << r.one("OUT"));
    return 0;
}

// Overlap friend <DIR>/<NAME> with int branches BR... (in order), read from a raw int32 file
// holding nbranch x N values (branch-major), as Int_t branches. An existing tree of that name is replaced.
static int cmd_write(const Req& r) {
    const Long64_t n = std::stoll(r.one("N"));
    const strv brs = r.many("BR");
    if (brs.empty()) throw std::runtime_error("write: no BR given");
    std::vector<std::vector<int>> cols(brs.size(), std::vector<int>(n));
    {
        std::ifstream in(r.one("IN"), std::ios::binary);
        for (auto& c : cols) in.read(reinterpret_cast<char*>(c.data()), n * sizeof(int));
        if (!in) throw std::runtime_error("short read of flag file");
    }
    OLOG(1, "write: opening " << r.one("FILE") << " (UPDATE), " << n << " entries, " << brs.size() << " branches");
    std::unique_ptr<TFile> f(TFile::Open(r.one("FILE").c_str(), "UPDATE"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + r.one("FILE") + " for UPDATE (permissions?)");
    const std::string dir = r.many("DIR").empty() ? "" : r.one("DIR"), name = r.one("NAME");
    TDirectory* d = dir.empty() ? (TDirectory*)f.get() : f->GetDirectory(dir.c_str());
    if (!d) throw std::runtime_error("no directory '" + dir + "' in " + r.one("FILE"));
    d->Delete((name + ";*").c_str());                // an earlier version of the tree, if any
    d->cd();
    auto* t = new TTree(name.c_str(), "overlap flags");  // owned by d
    std::vector<int> iv(brs.size(), 0);
    for (size_t k = 0; k < brs.size(); ++k) t->Branch(brs[k].c_str(), &iv[k], (brs[k] + "/I").c_str());
    for (Long64_t i = 0; i < n; ++i) {
        for (size_t k = 0; k < brs.size(); ++k) iv[k] = cols[k][i];
        t->Fill();
    }
    OLOG(1, "  filled " << t->GetEntries() << " entries into " << dir << "/" << name);
    t->Write("", TObject::kOverwrite);
    f->Close();
    OLOG(1, "  done");
    return 0;
}

// Number of universes (vector length at the first entry) of each BRANCH, looked up in the
// listed TREEs of FILE. Output lines "U<TAB>branch<TAB>n<TAB>tree"; missing branches omitted.
static int cmd_nuniv(const Req& r) {
    std::unique_ptr<TFile> f(TFile::Open(r.one("FILE").c_str(), "READ"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + r.one("FILE"));
    std::ofstream o(r.one("OUT"));
    const strv branches = r.many("BRANCH");
    for (const auto& tn : r.many("TREES")) {
        auto* t = dynamic_cast<TTree*>(f->Get(tn.c_str()));
        if (!t) { OLOG(1, "nuniv: no tree " << tn); continue; }
        if (t->GetEntries() == 0) { OLOG(1, "nuniv: " << tn << " is empty"); continue; }
        for (const auto& b : branches) {
            if (!t->GetBranch(b.c_str())) continue;
            TTreeFormula fm("ovl_n", b.c_str(), t);
            if (fm.GetNdim() == 0) continue;
            t->LoadTree(0);
            const int n = fm.GetNdata();
            OLOG(2, "  " << tn << ":" << b << " -> " << n << " universes");
            o << "U\t" << b << "\t" << n << "\t" << tn << "\n";
        }
    }
    return 0;
}

// Full vectors of many BRANCHes at the listed chain ENTRYs, in ONE pass over one chain (one process
// per tree, not per branch). Output, little-endian, per BRANCH in request order:
//   int32 ok (0 = the branch does not compile on this chain); if ok, per ENTRY: int32 n, then n doubles.
static int cmd_vecsmulti(const Req& r) {
    OvlChain c(r.many("FILE"), r.one("TREE"), r.many("FRIEND"));
    const strv brs = r.many("BRANCH"), ents = r.many("ENTRY");
    std::vector<std::unique_ptr<TTreeFormula>> fs(brs.size());
    {
        const int lvl = gErrorIgnoreLevel;
        gErrorIgnoreLevel = kFatal;                    // a missing branch is an answer here, not an error
        for (size_t i = 0; i < brs.size(); ++i) {
            fs[i].reset(new TTreeFormula(Form("ovl_vm%zu", i), brs[i].c_str(), c.main));
            if (fs[i]->GetNdim() == 0) fs[i].reset();
        }
        gErrorIgnoreLevel = lvl;
    }
    std::vector<std::vector<std::vector<double>>> vals(brs.size(), std::vector<std::vector<double>>(ents.size()));
    int cur = c.main->GetTreeNumber();
    for (size_t j = 0; j < ents.size(); ++j) {
        const Long64_t e = std::stoll(ents[j]);
        if (c.main->LoadTree(e) < 0) throw std::runtime_error("LoadTree failed at entry " + ents[j]);
        if (c.main->GetTreeNumber() != cur) {
            cur = c.main->GetTreeNumber();
            for (auto& f : fs) if (f) f->UpdateFormulaLeaves();
        }
        for (size_t i = 0; i < brs.size(); ++i) {
            if (!fs[i]) continue;
            const int nd = fs[i]->GetNdata();
            vals[i][j].resize(nd);
            for (int k = 0; k < nd; ++k) vals[i][j][k] = fs[i]->EvalInstance(k);
        }
    }
    std::ofstream o(r.one("OUT"), std::ios::binary);
    size_t nok = 0;
    for (size_t i = 0; i < brs.size(); ++i) {
        const int32_t ok = fs[i] ? 1 : 0;
        nok += ok;
        o.write(reinterpret_cast<const char*>(&ok), sizeof ok);
        if (!ok) continue;
        for (auto& v : vals[i]) {
            const int32_t n = (int32_t)v.size();
            o.write(reinterpret_cast<const char*>(&n), sizeof n);
            o.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(double));
        }
    }
    OLOG(1, "vecsmulti: " << nok << "/" << brs.size() << " branches at " << ents.size() << " entries");
    return 0;
}

// For each BRANCH (a spline knob; knob values in BRANCH_sigma): over EVERY entry of the chain, is
// the weight at knob value 0 exactly 1 (|w - 1| <= 1e-6)? Decides whether a grid that lacks 0 is
// the same knob as one that has it: PROfit inserts the CV (ratio 1) at 0 for the former.
// Output per BRANCH: "CV <tab> branch <tab> ok|missing <tab> entries with knob 0 <tab> entries with
// |w(0) - 1| > 1e-6 <tab> largest |w(0) - 1| <tab> entries without knob 0".
static int cmd_cvcheck(const Req& r) {
    OvlChain c(r.many("FILE"), r.one("TREE"), r.many("FRIEND"));
    const strv brs = r.many("BRANCH");
    const double tol = 1e-6;                         // |w(0) - 1| allowed
    std::vector<std::unique_ptr<TTreeFormula>> w(brs.size()), sg(brs.size());
    {
        const int lvl = gErrorIgnoreLevel;
        gErrorIgnoreLevel = kFatal;
        for (size_t i = 0; i < brs.size(); ++i) {
            w[i].reset(new TTreeFormula(Form("ovl_cvw%zu", i), brs[i].c_str(), c.main));
            sg[i].reset(new TTreeFormula(Form("ovl_cvs%zu", i), (brs[i] + "_sigma").c_str(), c.main));
            if (w[i]->GetNdim() == 0 || sg[i]->GetNdim() == 0) { w[i].reset(); sg[i].reset(); }
        }
        gErrorIgnoreLevel = lvl;
    }
    std::vector<long> with0(brs.size(), 0), bad(brs.size(), 0), without0(brs.size(), 0);
    std::vector<double> maxdev(brs.size(), 0);
    const Long64_t n = c.main->GetEntries();
    int cur = c.main->GetTreeNumber();
    for (Long64_t e = 0; e < n; ++e) {
        if (c.main->LoadTree(e) < 0) throw std::runtime_error("LoadTree failed at entry " + std::to_string(e));
        if (c.main->GetTreeNumber() != cur) {
            cur = c.main->GetTreeNumber();
            for (size_t i = 0; i < brs.size(); ++i) if (w[i]) { w[i]->UpdateFormulaLeaves(); sg[i]->UpdateFormulaLeaves(); }
        }
        for (size_t i = 0; i < brs.size(); ++i) {
            if (!w[i]) continue;
            const int ns = sg[i]->GetNdata(), nw = w[i]->GetNdata();
            int k = -1;
            for (int j = 0; j < ns && j < nw; ++j) if (sg[i]->EvalInstance(j) == 0) { k = j; break; }
            if (k < 0) { ++without0[i]; continue; }
            ++with0[i];
            const double d = std::fabs(w[i]->EvalInstance(k) - 1);
            if (!(d <= tol)) ++bad[i];                       // NaN counts as bad
            if (d > maxdev[i] || d != d) maxdev[i] = d;
        }
    }
    std::ofstream o(r.one("OUT"));
    for (size_t i = 0; i < brs.size(); ++i)
        o << "CV\t" << brs[i] << "\t" << (w[i] ? "ok" : "missing") << "\t" << with0[i] << "\t" << bad[i] << "\t"
          << maxdev[i] << "\t" << without0[i] << "\n";
    OLOG(1, "cvcheck: " << brs.size() << " knobs over " << n << " entries of " << r.one("TREE"));
    return 0;
}

// Helpers of trunc: one per-entry copy (SelCol), its branches (setup_cols), its values (fill_cols).
template <class T>
struct SelCol {
    std::vector<T>* in = nullptr;
    std::vector<T> out;
    std::vector<T> sig;
    std::vector<size_t> idx;
};
static std::vector<double> parse_list(const std::string& s) {
    std::vector<double> v;
    std::stringstream ss(s);
    std::string t;
    while (std::getline(ss, t, ',')) if (!t.empty()) v.push_back(std::stod(t));
    return v;
}
template <class T>
static void setup_cols(TTree* t, TTree* o, std::vector<SelCol<T>>& cols, const strv& olds, const strv& news,
                       const strv& idxs, const strv& sigs, const std::vector<size_t>& which) {
    cols.resize(which.size());
    for (size_t k = 0; k < which.size(); ++k) {
        const size_t i = which[k];
        for (double x : parse_list(idxs[i])) cols[k].idx.push_back((size_t)x);
        t->SetBranchAddress(olds[i].c_str(), &cols[k].in);
        o->Branch(news[i].c_str(), &cols[k].out);
        if (sigs[i] != "-") {
            for (double x : parse_list(sigs[i])) cols[k].sig.push_back((T)x);
            o->Branch((news[i] + "_sigma").c_str(), &cols[k].sig);
        }
    }
}
template <class T>
static void fill_cols(std::vector<SelCol<T>>& cols, const strv& olds, const std::vector<size_t>& which, Long64_t e) {
    for (size_t k = 0; k < cols.size(); ++k) {
        auto& c = cols[k];
        c.out.resize(c.idx.size());
        for (size_t j = 0; j < c.idx.size(); ++j) {
            if (c.idx[j] >= c.in->size())
                throw std::runtime_error(olds[which[k]] + " has only " + std::to_string(c.in->size()) +
                                         " universes at entry " + std::to_string(e));
            c.out[j] = (*c.in)[c.idx[j]];
        }
    }
}
// Vector length of branch `name` (vector<double>/vector<float>) at entry 0, or -1.
static long first_len(TTree* t, const std::string& name, const std::string& cls) {
    if (t->GetEntries() == 0) return -1;
    TBranch* b = t->GetBranch(name.c_str());
    long n = -1;
    if (cls == "vector<double>") {
        std::vector<double> buf; std::vector<double>* p = &buf;     // caller-owned: ROOT never deletes it
        b->SetAddress(&p); if (b->GetEntry(0) > 0) n = (long)buf.size(); b->ResetAddress();
    } else {
        std::vector<float> buf; std::vector<float>* p = &buf;
        b->SetAddress(&p); if (b->GetEntry(0) > 0) n = (long)buf.size(); b->ResetAddress();
    }
    return n;
}

// OUTTREE in FILE with the OLD branches of TREE copied under NEW names, each std::vector reduced to
// the universes listed in IDX ("i,j,k", same element type as the original). If SIGMA is not "-", a
// NEW_sigma branch with those knob values is written too. Copies whose OLD branch TREE lacks are
// skipped (no separate `names` probe is needed); with none left, an entry-aligned placeholder tree
// is written, so every file of an MCFile carries the friend. An existing OUTTREE is replaced.
// A copy of a WHOLE vector (IDX = 0..n-1, n = its length at entry 0) is a
// pure rename: its compressed baskets are copied (CloneTree "fast") instead of being decompressed,
// re-filled and re-compressed event by event. Subset copies and _sigma branches are filled per entry.
static int cmd_trunc(const Req& r) {
    const std::string fn = r.one("FILE"), tree = r.one("TREE"), outname = r.one("OUTTREE");
    strv olds = r.many("OLD"), news = r.many("NEW"), idxs = r.many("IDX"), sigs = r.many("SIGMA");
    if (olds.size() != news.size() || olds.size() != idxs.size() || olds.size() != sigs.size())
        throw std::runtime_error("OLD/NEW/IDX/SIGMA size mismatch");
    std::unique_ptr<TFile> f(TFile::Open(fn.c_str(), "UPDATE"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + fn + " for UPDATE");
    auto* t = dynamic_cast<TTree*>(f->Get(tree.c_str()));
    if (!t) throw std::runtime_error("no tree " + tree + " in " + fn);
    const std::string dir = tree.find('/') == std::string::npos ? "" : tree.substr(0, tree.rfind('/'));
    const std::string oname = outname.find('/') == std::string::npos ? outname : outname.substr(outname.rfind('/') + 1);
    TDirectory* d = dir.empty() ? (TDirectory*)f.get() : f->GetDirectory(dir.c_str());
    if (!d) throw std::runtime_error("no directory " + dir + " in " + fn);
    d->Delete((oname + ";*").c_str());               // an earlier version of the tree, if any
    {                                                // drop copies whose OLD branch this tree lacks
        strv o2, n2, i2, s2;
        for (size_t i = 0; i < olds.size(); ++i)
            if (t->GetBranch(olds[i].c_str())) { o2.push_back(olds[i]); n2.push_back(news[i]); i2.push_back(idxs[i]); s2.push_back(sigs[i]); }
        olds.swap(o2); news.swap(n2); idxs.swap(i2); sigs.swap(s2);
    }
    const Long64_t n = t->GetEntries();
    std::vector<std::string> cls(olds.size());
    for (size_t i = 0; i < olds.size(); ++i) {
        TBranch* b = t->GetBranch(olds[i].c_str());
        if (!b) throw std::runtime_error("no branch " + olds[i] + " in " + tree);
        cls[i] = b->GetClassName();
        if (cls[i] != "vector<double>" && cls[i] != "vector<float>")
            throw std::runtime_error(olds[i] + " is " + cls[i] + ", expected vector<double> or vector<float>");
    }
    // which copies are whole-vector renames (first occurrence of each OLD only: a clone holds one copy)
    std::vector<char> fast(olds.size(), 0);
    if (n > 0) {
        std::map<std::string, int> seen;
        for (size_t i = 0; i < olds.size(); ++i) {
            if (seen.count(olds[i])) continue;
            const std::vector<double> ix = parse_list(idxs[i]);
            bool contiguous = true;
            for (size_t j = 0; j < ix.size(); ++j) contiguous &= (ix[j] == (double)j);
            if (contiguous && !ix.empty() && first_len(t, olds[i], cls[i]) == (long)ix.size()) { fast[i] = 1; seen[olds[i]] = 1; }
        }
    }
    std::vector<size_t> nf;                          // the copies filled per entry
    for (size_t i = 0; i < olds.size(); ++i) if (!fast[i]) nf.push_back(i);
    const size_t nfast = olds.size() - nf.size();
    d->cd();
    TTree* o = nullptr;
    if (nfast) {
        t->SetBranchStatus("*", 0);
        for (size_t i = 0; i < olds.size(); ++i) if (fast[i]) t->SetBranchStatus(olds[i].c_str(), 1);
        o = t->CloneTree(-1, "fast");
        if (!o || o->GetEntries() != n) throw std::runtime_error("fast clone of " + tree + " failed");
        o->SetName(oname.c_str());
        o->SetTitle("shared weights on the common universes / knob points");
        for (size_t i = 0; i < olds.size(); ++i) {
            if (!fast[i]) continue;
            TBranch* b = o->GetBranch(olds[i].c_str());
            if (!b) throw std::runtime_error("cloned tree lacks " + olds[i]);
            b->SetName(news[i].c_str()); b->SetTitle(news[i].c_str());
            for (auto* l : *b->GetListOfLeaves()) { static_cast<TLeaf*>(l)->SetName(news[i].c_str()); static_cast<TLeaf*>(l)->SetTitle(news[i].c_str()); }
        }
    } else {
        o = new TTree(oname.c_str(), olds.empty() ? "placeholder: no selected weights needed"
                                                  : "shared weights on the common universes / knob points");
    }
    // per-entry part: subset copies, plus _sigma branches of every copy that has SIGMA
    t->SetBranchStatus("*", 0);
    std::vector<size_t> wd, wf;
    bool need_read = false;
    for (size_t i : nf) {
        t->SetBranchStatus(olds[i].c_str(), 1);
        need_read = true;
        (cls[i] == "vector<double>" ? wd : wf).push_back(i);
    }
    std::vector<SelCol<double>> cd;
    std::vector<SelCol<float>> cf;
    std::vector<TBranch*> added;
    {
        const int before = o->GetListOfBranches()->GetEntries();
        setup_cols(t, o, cd, olds, news, idxs, sigs, wd);
        setup_cols(t, o, cf, olds, news, idxs, sigs, wf);
        for (int k = before; k < o->GetListOfBranches()->GetEntries(); ++k) added.push_back((TBranch*)o->GetListOfBranches()->At(k));
    }
    // constant _sigma branches for fast (renamed) copies
    std::vector<std::vector<double>> sig_d;
    std::vector<std::vector<float>> sig_f;
    sig_d.reserve(olds.size()); sig_f.reserve(olds.size());
    for (size_t i = 0; i < olds.size(); ++i) {
        if (!fast[i] || sigs[i] == "-") continue;
        if (cls[i] == "vector<double>") { sig_d.emplace_back(); for (double x : parse_list(sigs[i])) sig_d.back().push_back(x);
                                          added.push_back(o->Branch((news[i] + "_sigma").c_str(), &sig_d.back())); }
        else                            { sig_f.emplace_back(); for (double x : parse_list(sigs[i])) sig_f.back().push_back((float)x);
                                          added.push_back(o->Branch((news[i] + "_sigma").c_str(), &sig_f.back())); }
    }
    int dummy = 0;
    if (olds.empty()) o->Branch("ovl_trunc_placeholder", &dummy, "ovl_trunc_placeholder/I");
    OLOG(1, "trunc: " << fn << " : " << tree << " -> " << oname << " (" << olds.size() << " branches: " << nfast
                      << " basket-copied, " << nf.size() << " per entry; " << n << " entries)");
    const bool loop = !nfast || need_read || !added.empty();
    for (Long64_t e = 0; loop && e < n; ++e) {
        if (need_read) t->GetEntry(e);
        fill_cols(cd, olds, wd, e);
        fill_cols(cf, olds, wf, e);
        if (nfast) { for (auto* b : added) b->Fill(); }
        else o->Fill();
    }
    if (nfast) o->SetEntries(n);
    o->Write("", TObject::kOverwrite);
    f->Close();
    std::cout << "TRUNCATED\t" << olds.size() << std::endl;
    return 0;
}

// Copy tree SRCTREE of file SRC into FILE as OUTTREE (fast clone, baskets untouched), creating
// the directory if needed. The copy must have as many entries as MAINTREE in FILE (friends are
// matched entry by entry).
static int cmd_import(const Req& r) {
    const std::string fn = r.one("FILE"), src = r.one("SRC"), st = r.one("SRCTREE"), ot = r.one("OUTTREE");
    std::unique_ptr<TFile> fs(TFile::Open(src.c_str(), "READ"));
    if (!fs || fs->IsZombie()) throw std::runtime_error("cannot open " + src);
    auto* t = dynamic_cast<TTree*>(fs->Get(st.c_str()));
    if (!t) throw std::runtime_error("no tree " + st + " in " + src);
    std::unique_ptr<TFile> f(TFile::Open(fn.c_str(), "UPDATE"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + fn + " for UPDATE");
    auto* m = dynamic_cast<TTree*>(f->Get(r.one("MAINTREE").c_str()));
    if (!m) throw std::runtime_error("no tree " + r.one("MAINTREE") + " in " + fn);
    if (m->GetEntries() != t->GetEntries())
        throw std::runtime_error(st + " in " + src + " has " + std::to_string(t->GetEntries()) + " entries but " +
                                 r.one("MAINTREE") + " has " + std::to_string(m->GetEntries()) + ": not entry-aligned");
    const std::string dir = ot.find('/') == std::string::npos ? "" : ot.substr(0, ot.rfind('/'));
    const std::string name = ot.substr(ot.rfind('/') + 1);
    TDirectory* d = dir.empty() ? (TDirectory*)f.get() : f->GetDirectory(dir.c_str());
    if (!d) { f->mkdir(dir.c_str()); d = f->GetDirectory(dir.c_str()); }
    if (d->Get(name.c_str())) d->Delete((name + ";*").c_str());
    d->cd();
    TTree* c = t->CloneTree(-1, "fast");
    if (!c) throw std::runtime_error("CloneTree failed for " + st);
    c->SetName(name.c_str());
    c->Write(name.c_str(), TObject::kOverwrite);
    OLOG(1, "import: " << src << ":" << st << " -> " << fn << ":" << ot << " (" << c->GetEntries() << " entries)");
    f->Close();
    return 0;
}

// OUTTREE in FILE (entry-aligned with TREE) holding no-op two-knot dials BR: weights {1, 1} at
// knob points {0, 1} -- what reBruce writes outside a calculator's domain. For samples that have
// no fake-data tree but are covered by a dial's apply_to_subchannel.
static int cmd_unitdials(const Req& r) {
    const std::string fn = r.one("FILE"), tree = r.one("TREE"), ot = r.one("OUTTREE");
    std::unique_ptr<TFile> f(TFile::Open(fn.c_str(), "UPDATE"));
    if (!f || f->IsZombie()) throw std::runtime_error("cannot open " + fn + " for UPDATE");
    auto* t = dynamic_cast<TTree*>(f->Get(tree.c_str()));
    if (!t) throw std::runtime_error("no tree " + tree + " in " + fn);
    const std::string dir = ot.find('/') == std::string::npos ? "" : ot.substr(0, ot.rfind('/'));
    const std::string name = ot.substr(ot.rfind('/') + 1);
    TDirectory* d = dir.empty() ? (TDirectory*)f.get() : f->GetDirectory(dir.c_str());
    if (!d) throw std::runtime_error("no directory " + dir + " in " + fn);
    if (d->Get(name.c_str())) d->Delete((name + ";*").c_str());
    d->cd();
    auto* o = new TTree(name.c_str(), "no-op fake-data dials (weight 1 at every knob point)");
    const strv brs = r.many("BR");
    std::vector<double> w{1.0, 1.0}, sg{0.0, 1.0};
    for (const auto& b : brs) { o->Branch(b.c_str(), &w); o->Branch((b + "_sigma").c_str(), &sg); }
    for (Long64_t e = 0; e < t->GetEntries(); ++e) o->Fill();
    o->Write("", TObject::kOverwrite);
    OLOG(1, "unitdials: " << fn << ":" << ot << " (" << brs.size() << " dials, " << t->GetEntries() << " entries)");
    f->Close();
    return 0;
}

static int run_one(const char* fn) {
    Req r = read_req(fn);
    if (!r.many("VERBOSE").empty()) g_verbose = std::stoi(r.one("VERBOSE"));
    const std::string cmd = r.one("CMD");
    OLOG(1, "cmd=" << cmd << " request=" << fn << " ROOT " << gROOT->GetVersion());
    if (cmd == "names") return cmd_names(r);
    if (cmd == "eval") return cmd_eval(r);
    if (cmd == "write") return cmd_write(r);
    if (cmd == "nuniv") return cmd_nuniv(r);
    if (cmd == "unitdials") return cmd_unitdials(r);
    if (cmd == "import") return cmd_import(r);
    if (cmd == "vecsmulti") return cmd_vecsmulti(r);
    if (cmd == "cvcheck") return cmd_cvcheck(r);
    if (cmd == "trunc") return cmd_trunc(r);
    throw std::runtime_error("unknown CMD " + cmd);
}

int main(int argc, char** argv) {
    if (argc < 2) { std::cerr << "usage: ovl_tool <request.txt> [<request2.txt> ...]\n"; return 1; }
    gROOT->SetBatch(true);
    gErrorIgnoreLevel = kError;
    for (int i = 1; i < argc; ++i) {
        try {
            const int rc = run_one(argv[i]);
            if (rc) return rc;
        } catch (const std::exception& e) {
            std::cerr << "ERROR: " << e.what() << (argc > 2 ? std::string(" [request ") + argv[i] + "]" : std::string()) << std::endl;
            return 2;
        }
    }
    return 0;
}
