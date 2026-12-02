// caf_knobs.C -- print the knob value of every universe of every weight set in a CAF's globalTree,
// and whether cafpyana's makedf/getsyst.py labels the +/- sigma ones correctly.
//
//   root -l -b -q 'caf_knobs.C("file.flat.caf.root")'                  all weight sets
//   root -l -b -q 'caf_knobs.C("file.flat.caf.root", "multisigma")'    names containing "multisigma"
//
// globalTree holds one caf::SRGlobal (written by CAFMaker::AddGlobalTreeToFile). Its
// wgts[i].map[j].vals are the knob values of each universe; the nested map is streamed memberwise,
// which uproot cannot read, but ROOT can. If ROOT already has a dictionary for caf::SRGlobal (e.g.
// sbnanaobj is set up and autoloaded), that is used; otherwise the four classes are declared here,
// member for member as in sbnanaobj/StandardRecord, and ROOT reads them from the class
// descriptions stored in the file. Either way no compilation step is needed.
//
// getsyst.py names +/- sigma universes by position: 0 -> ps1, 1 -> ms1, 2 -> ps2, ... i.e. it
// assumes knob values [+1, -1, +2, -2, +3, -3].
#include "TClass.h"
#include "TError.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TSystem.h"
#include <memory>
#include "TInterpreter.h"
#include "TROOT.h"
#include "TString.h"
#include <cstdio>

namespace caf_knobs_detail {
// As in sbnanaobj/StandardRecord (SREnums.h, SRWeightParam.h, SRWeightMapEntry.h, SRWeightPSet.h, SRGlobal.h)
const char* kClasses = R"CODE(
#include <string>
#include <vector>
namespace caf {
  enum ReweightType_t { kDefaultRWType = -1, kMultiSim = 0, kPMNSigma = 1, kFixed = 2, kMultiSigma = 3 };
  class SRWeightParam {
  public:
    std::string name;
    float mean;
    float width;
    int covidx;
  };
  class SRWeightMapEntry {
  public:
    SRWeightParam param;
    std::vector<float> vals;
  };
  class SRWeightPSet {
  public:
    std::string name;
    ReweightType_t type;
    int nuniv;
    std::vector<float> covmx;
    std::vector<SRWeightMapEntry> map;
  };
  class SRGlobal {
  public:
    std::vector<SRWeightPSet> wgts;
  };
}
)CODE";

const char* kReader = R"CODE(
#include "TFile.h"
#include "TTree.h"
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>
void caf_knobs_read(const char* fn, const char* filter) {
  TFile* f = TFile::Open(fn);
  if (!f || f->IsZombie()) { printf("cannot open %s\n", fn); return; }
  TTree* t = (TTree*)f->Get("globalTree");
  if (!t) { printf("no globalTree in %s\n", fn); return; }
  caf::SRGlobal* g = nullptr;
  if (t->SetBranchAddress("global", &g) < 0 || t->GetEntry(0) <= 0 || !g) { printf("cannot read globalTree.global\n"); return; }

  const std::vector<float> getsyst{+1, -1, +2, -2, +3, -3};
  const char* tname[] = {"multisim", "pm1sigma", "fixed", "multisigma"};
  int n_ok = 0, n_rev = 0, n_other = 0;
  printf("%s: %zu weight sets\n", fn, g->wgts.size());
  for (const auto& s : g->wgts) {
    if (*filter && s.name.find(filter) == std::string::npos) continue;
    const int ty = (int)s.type;
    printf("\n%s  (type %d %s, %d universe(s), %zu parameter(s))\n", s.name.c_str(), ty,
           ty >= 0 && ty <= 3 ? tname[ty] : "?", s.nuniv, s.map.size());
    for (const auto& e : s.map) {
      printf("    %-28s vals [", e.param.name.c_str());
      const size_t nshow = e.vals.size() > 12 ? 12 : e.vals.size();
      for (size_t i = 0; i < nshow; ++i) printf("%s%g", i ? ", " : "", e.vals[i]);
      if (e.vals.size() > nshow) printf(", ... (%zu values)", e.vals.size());
      printf("]");
      if (ty == 3 && e.vals.size() > 1) {                      // +/- sigma: compare with getsyst's assumption
        bool same = true, mirror = true;
        for (size_t i = 0; i < e.vals.size() && i < getsyst.size(); ++i) {
          same &= std::fabs(e.vals[i] - getsyst[i]) < 1e-4;
          mirror &= std::fabs(e.vals[i] + getsyst[i]) < 1e-4;
        }
        if (same) { printf("  -> getsyst CORRECT"); ++n_ok; }
        else if (mirror) { printf("  -> getsyst REVERSED (its ps<n> is the -n universe)"); ++n_rev; }
        else { printf("  -> neither convention"); ++n_other; }
      }
      printf("\n");
    }
  }
  printf("\n+/- sigma parameters: getsyst CORRECT %d, REVERSED %d, neither %d\n", n_ok, n_rev, n_other);
  f->Close();
}
)CODE";
bool ready = false;
}

void caf_knobs(const char* fn, const char* filter = "") {
  using namespace caf_knobs_detail;
  if (!ready) {
    TClass* c = TClass::GetClass("caf::SRGlobal");        // triggers autoloading of sbnanaobj if set up
    const bool have = c && c->HasDictionary();
    // With a dictionary, cling knows the classes only by forward declaration: parse the real header.
    // If it cannot be found (or there is no dictionary), define the classes here; completing a
    // forward declaration is fine, and the layout is the same as sbnanaobj's.
    bool header = false;
    if (have) {                                            // only try the header if it exists on the include path
      TString dirs = TString(gInterpreter->GetIncludePath()).ReplaceAll("-I", " ").ReplaceAll("\"", " ");
      if (const char* env = gSystem->Getenv("ROOT_INCLUDE_PATH")) dirs += TString(" ") + TString(env).ReplaceAll(":", " ");
      std::unique_ptr<TObjArray> tok(dirs.Tokenize(" "));
      for (auto* o : *tok) {
        const TString h = ((TObjString*)o)->String() + "/sbnanaobj/StandardRecord/SRGlobal.h";
        if (!gSystem->AccessPathName(h)) { header = gInterpreter->Declare("#include \"sbnanaobj/StandardRecord/SRGlobal.h\""); break; }
      }
    }
    printf("caf::SRGlobal: %s\n", header ? "using sbnanaobj's dictionary and header"
                                   : have ? "sbnanaobj dictionary loaded but its header not found; using this macro's classes"
                                          : "no dictionary; using this macro's copy of the classes");
    if (!header && !gInterpreter->Declare(kClasses)) { printf("could not declare the CAF classes\n"); return; }
    if (!gInterpreter->Declare(kReader)) { printf("could not compile the reader\n"); return; }
    ready = true;
  }
  gROOT->ProcessLine(Form("caf_knobs_read(\"%s\", \"%s\");", fn, filter));
}
