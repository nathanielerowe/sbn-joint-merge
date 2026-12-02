// data_coverage.C -- do the Gumple and SPINE data samples cover the same runs? Estimate SPINE's data POT.
//
//   root -l -b -q 'data_coverage.C("<merged Gumple data files, comma separated>", "<merged SPINE data file>",
//                                  "<SPINE data tree>", <Gumple data POT>)'
// e.g. (SBND, files of the DataMC merge):
//   root -l -b -q 'data_coverage.C("/flare/neutrinoGPU/SBN_PROfit/merged_datamc/gumple/GUMP/SBND_SpringBNBData_Fixed_Dev_sbruce.root,/flare/neutrinoGPU/SBN_PROfit/merged_datamc/gumple/MAPLEMP/SBND_SpringBNBData_Fixed_Dev_sbruce.root", "/flare/neutrinoGPU/SBN_PROfit/merged_datamc/spine/sbnd_run1_data.root", "events/sbnd_bnblight/selected", 4.528e18)'
//
// Reads the merged copies with their _ovl friends (needs the merge run with both sides written):
//   Gumple: every entry is selected; matched if ovl_spine != 0
//   SPINE : selected if ovl_spine != 0 (its own channel bits); matched if ovl_gump != 0
// Per run it counts selected and matched events. Runs only one sample contains are exposure the other
// lacks. If selected events are proportional to exposure, SPINE's data POT is estimated as
//   POT_gumple * (Gumple selections in runs SPINE also has) / (all Gumple selections)
//              * (all SPINE selections) / (SPINE selections in runs Gumple also has)
// i.e. Gumple's POT restricted to the common runs, scaled up by SPINE's own extra runs.
#include "TChain.h"
#include "TTreeFormula.h"
#include <cstdio>
#include <map>
#include <sstream>
#include <string>
#include <vector>

struct Count { long sel = 0, matched = 0; };

static std::map<long, Count> per_run(TChain& c, TChain& ovl, const char* runbr, const char* selexpr, const char* matchexpr) {
  c.AddFriend(&ovl);
  TTreeFormula run("run", runbr, &c), sel("sel", selexpr, &c), mat("mat", matchexpr, &c);
  std::map<long, Count> m;
  int tree = -1;
  for (Long64_t e = 0; e < c.GetEntries(); ++e) {
    c.LoadTree(e);
    if (c.GetTreeNumber() != tree) { tree = c.GetTreeNumber(); run.UpdateFormulaLeaves(); sel.UpdateFormulaLeaves(); mat.UpdateFormulaLeaves(); }
    run.GetNdata(); sel.GetNdata(); mat.GetNdata();
    if (sel.EvalInstance() == 0) continue;
    Count& k = m[(long)run.EvalInstance()];
    ++k.sel;
    if (mat.EvalInstance() != 0) ++k.matched;
  }
  return m;
}

void data_coverage(const char* gumple_files, const char* spine_file, const char* spine_tree, double gumple_pot) {
  TChain g("SelectedEvents"), go("SelectedEvents_ovl");
  std::stringstream ss(gumple_files); std::string f;
  while (std::getline(ss, f, ',')) { if (f.empty()) continue; g.Add(f.c_str()); go.Add(f.c_str()); }
  TChain s(spine_tree), so((std::string(spine_tree) + "_ovl").c_str());
  s.Add(spine_file); so.Add(spine_file);
  if (g.GetEntries() == 0 || s.GetEntries() == 0) { printf("ERROR: empty input (Gumple %lld, SPINE %lld entries)\n", g.GetEntries(), s.GetEntries()); return; }
  if (go.GetEntries() != g.GetEntries() || so.GetEntries() != s.GetEntries()) { printf("ERROR: _ovl friends missing or misaligned (merge with both sides written?)\n"); return; }
  const char* grun = g.GetBranch("run") ? "run" : "Run";
  const char* srun = s.GetBranch("Run") ? "Run" : "run";
  auto G = per_run(g, go, grun, "1", "ovl_spine != 0");
  auto S = per_run(s, so, srun, "ovl_spine != 0", "ovl_gump != 0");

  long g_all = 0, g_common = 0, s_all = 0, s_common = 0, m_common = 0;
  std::vector<long> only_g, only_s;
  for (auto& [r, k] : G) { g_all += k.sel; if (S.count(r)) { g_common += k.sel; m_common += k.matched; } else only_g.push_back(r); }
  for (auto& [r, k] : S) { s_all += k.sel; if (G.count(r)) s_common += k.sel; else only_s.push_back(r); }
  printf("runs: Gumple %zu, SPINE %zu, common %zu\n", G.size(), S.size(), G.size() - only_g.size());
  printf("selected events: Gumple %ld (%ld in common runs), SPINE %ld (%ld in common runs); matched %ld\n",
         g_all, g_common, s_all, s_common, m_common);
  auto show = [](const char* what, const std::vector<long>& v) {
    printf("  runs only in %s: %zu", what, v.size());
    for (size_t i = 0; i < v.size() && i < 12; ++i) printf("%s%ld", i ? ", " : " (", v[i]);
    printf("%s\n", v.empty() ? "" : (v.size() > 12 ? ", ...)" : ")"));
  };
  show("Gumple", only_g); show("SPINE", only_s);
  if (g_common && s_common) {
    printf("matched fraction in common runs: %.3f of Gumple's, %.3f of SPINE's selections\n",
           double(m_common) / g_common, double(m_common) / s_common);
    const double est = gumple_pot * double(g_common) / g_all * double(s_all) / s_common;
    printf("SPINE data POT estimate: %.4g  (Gumple %.4g; ratio %.3f)\n", est, gumple_pot, est / gumple_pot);
  } else {
    printf("no common runs: the two data samples do not overlap at all\n");
  }
}
