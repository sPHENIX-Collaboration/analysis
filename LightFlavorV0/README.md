# LightFlavorV0: K0S, Λ, Λ̄ spectra and ratios in sPHENIX run-3 p+p

Analysis chain of the light-flavour V0 measurement in p+p at 200 GeV: K0S, Λ, Λ̄ spectra,
(Λ+Λ̄)/2K0S and Λ̄/Λ versus pT and multiplicity class (silicon seeds, nSiSeeds), and the comparison
with STAR (PRC 75, 064901). Selection s7 (topological cuts + data dE/dx PID cut for Λ, Λ̄).

- **Code and configuration only.** Outputs go to shared disk (`LFV0_OUT`), one directory per result set.
  Nothing is written into the clone; ROOT libraries are built in a node-local work directory.
- **Location-independent.** The scripts take the package directory from their own location.
- **Result sets.** A result set is one reconstruction + its inputs (`config/sets/<set>.cfg`). Sets never
  overwrite each other.
- **Site.** Written for SDCC (releases from `/opt/sphenix/core/bin/sphenix_setup.sh`).

## Status

| Part | State |
|---|---|
| Analysis stages (correction, cut-variation systematics, toys, budget, tables, plots) | in the package; set `ana581_2026p005` reproduces the note of 2026-12-27 (see [Acceptance test](#acceptance-test)) |
| Production stages (data candidates and fills, embedding, vertex-efficiency trees, crossing-0 simulation) | **not in the package yet**; the scripts that made the inputs of `ana581_2026p005` are listed in `docs/CHAIN.md` |
| Result set `ana591_2026p007` (17 runs) | configuration only, inputs not produced |

## Directory layout

| Directory | Content |
|---|---|
| `config/` | `lfv0.cfg` (defaults: output location, normalisation, settings of the correction macro), `tags.cfg` (result tags and variations), `sets/<set>.cfg` (inputs of a result set), run lists |
| `scripts/` | one script per stage, `run_analysis.sh` (all analysis stages), `accept.sh` (acceptance test), `env.sh` (sourced by all) |
| `macros/` | ROOT macros and headers: `effcls4.C` (data fill, class counts, correction), `xsec0.C` (cross sections, STAR comparison), `vtxcls.C`, `nb12.C`, `combeff.C`, `cutsys6.C`, `pideff7.C`, `masschk.C`, cuts and binning |
| `python/` | toys (`vtxtoy.py`), budget (`sysbud.py`), tables (`mk_*.py`), figures (`clsplot.py`, `sysplot5.py`, `sysplot6.py`, `bmnsi.py`) |
| `util/` | `rootslot.sh` (limits the ROOT processes run at the same time on a login node) |
| `docs/` | `CHAIN.md`: the full chain, stage by stage, with the inputs each stage needs and where they came from |

## Quick start

```bash
cd LightFlavorV0
export LFV0_SET=ana581_2026p005          # result set (default: ana591_2026p007)
setsid nohup bash scripts/run_analysis.sh > /dev/null 2>&1 &      # about 25 min on a login node
cat $LFV0_OUT/$LFV0_SET/logs/run_analysis.txt                     # progress; ends with RUN END
```

Single stages, in order: `correct.sh [tag ...]`, `cutsys.sh`, `toys.sh [N]`, `budget.sh`, `tables.sh`,
`plots.sh`. Each checks its inputs first and returns non-zero on failure. The plots need a python with
matplotlib: run `scripts/setup_python.sh` once (makes `$LFV0_OUT/venv`) or set `LFV0_PYPLOT`.

## Configuration

`config/lfv0.cfg` (every value can be set in the environment instead):

| Variable | Default | Meaning |
|---|---|---|
| `LFV0_SET` | `ana591_2026p007` | result set |
| `LFV0_OUT` | `/sphenix/tg/tg01/hf/yezhenyu/Hadronization/LightFlavorV0_out` | output root on shared disk |
| `LFV0_SCRATCH` | `/tmp/${USER}_lfv0` | node-local work directories |
| `LFV0_NROOT` | 2 | ROOT processes at the same time on the login node |
| `SMBD`, `SINEL` | 24.0, 42 mb | normalisation of crossing 0 (bit 12) and of crossings 1–359 |
| `ENV_BASE` | | settings of the correction macro common to all tags |
| `NTOY` | 60 | toys of the vertex-efficiency file |

`config/tags.cfg`: one line per tag (Λ fill, vertex file, changes of `ENV_BASE`). `s7` is the result;
`s7va`, `s7n25`, `s7n35`, `s6`, `s6p3`, `s6p5`, `s5`, `s6t` feed the systematic budget; `s6v` is the
selection without the PID cut.

`config/sets/<set>.cfg`: release, run list, label, and the input files of the analysis stages (data fills,
class counts, V0 efficiencies, vertex efficiencies, feed-down, signal-window fractions, PID efficiency,
cut-variation fills, bit-12 count).

## Outputs of a result set (`$LFV0_OUT/<set>/`)

| Path | Content |
|---|---|
| `logs/cls4m_<tag>.txt`, `logs/xs0_<tag>.txt` | correction and cross-section logs (the numbers) |
| `figures/xs0_<tag>/` | ROOT figures and `cls4m_<tag>_{yields,ratios}.root` |
| `logs/cutsys6.txt`, `logs/vtxtoy.txt`, `logs/vtxtoy/` | cut-variation systematics, toy summary, toy files |
| `sys/sysbud.json`, `sys/sysbud.txt` | systematic budget, per bin and integrated |
| `analysis_note/tables/` | LaTeX tables and number macros |
| `sys/`, `cls/`, `bmnsi/` | final figures (png) |
| `logs/provenance.txt`, `logs/inputs_md5.txt` | per stage run: date, host, release, ROOT version, package commit; checksums of the inputs |

## Acceptance test

`scripts/accept.sh` compares the outputs of a set with reference outputs named in its configuration
(`REF_*`). For `ana581_2026p005` the reference is the analysis of the note of 2026-12-27: for the ten
tags the correction logs and the cross-section lines, the cut-variation log, the 61 toy vertex files
and the toy summary, `sysbud.json`, and ten table files. Every item must differ in 0 lines; the only
normalisation is the file-name prefix `18runs_mix_` of the reference, which the package dropped (it
appears in the logs and in one table caption). The figures (png) are not compared.
The result of the last run is in `logs/accept.txt` of the set.

## Changes with respect to the scripts the note was made with

The macros and python scripts are the ones of the note, with these changes only:
include paths (headers are in `macros/`); file names without the `18runs_mix_` prefix; the label of the
run sample in figures and captions comes from `LABEL` of the set (`LFV0_LABEL`); `mk_cls7.py` uses the
python of the release.
