---
name: aidock
description: "Take an AiDock known-pocket rigid-docking request from original inputs to checked poses and a user-facing result. Resolve routine preparation decisions from evidence; also use for explicit plan-only or inputs-only work. Not for unknown-pocket search, method validation or platform implementation."
---

# AiDock operator skill

## Discovery, scope and permissions

From a matching extracted release source/sdist, start with README.md and read
`skills/aidock/SKILL.md` (this file) before operating. Load the file as local
Agent instructions using the host's normal read-file facility; no particular
Agent provider is required. This skill has no repository-private skill,
network service or provider dependency. Pip installs the Python distribution;
**pip does not automatically install or register this Agent skill**. Keep the
matching extracted source beside the installed wheel so its instructions and
[blank worksheet](../../examples/agent-handoff/decision-worksheet.blank.json)
and [blank v2 config](../../examples/agent-handoff/reviewed-v2.blank.toml) remain
available offline. Do not copy an old installed skill over a new release silently.

For a request to dock a protein and small molecule at a known site, the
default deliverable is actual docked poses, quality-control status and a
user-facing result. A direct request to run a complete docking job can cover
one end-to-end dispatch: resolve routine choices, plan, run, check and report.
Host permissions constrain this scope; they do not grant it. For an explicitly
requested single full job with no narrower limits, record one input pair and
site, one runner version probe, one docking attempt, zero retries and zero
extra probes or figure ranks unless requested. Return the checked pose files
and report. Extra cases, installation, structure substitution and publication
are outside this default. A request only to plan, review or stage inputs
ends at that boundary. The skill never grants permission itself.

**Check scope once up front:** record covered stages, routine modeling choices,
setup/read-only checks, exact Vina/probe budget, retry limit and
presentation/rank budget. Continue through covered stages without asking
the user to select a mode or approve individual residues. Stop on an
out-of-scope action, exhausted budget, failure or consequential unresolved or
unrepresentable choice; no hidden retry, added case, installation or publication.

Check OS/architecture, exact Python/distribution/version and installed artifact
hashes, user/foreign-site isolation, locked dependency/import/pip-check receipts,
working directory and fresh output parents before permitted work. Do not install
missing tools automatically. Basic checks and JSON/text preflight within that
dispatch need no new authorization. The installed script and `python -m aidd_docking`
share one entry; use the validated absolute prefix Python in examples. Later
native execution requires a separately verified supported Vina1.2.7 binary and
presentation/figure tools; a matching banner is not official-build authentication.
Do not probe Vina from preflight, plan, import or help. Use existing setup evidence
or `check-vina --executable PATH` when its probe is covered by that scope.

For the source release's public input recipe read
[BRD4 public inputs](../../examples/agent-handoff/BRD4_PUBLIC_INPUTS.md).
It supplies input identities, not exclusions, state choices or a filled config.
P38 is retained-only same-version regression; its exact public ligand was not
demonstrated. Neither designation is a completed case or final release claim.

## Authoritative generic workflow

This guide is for an Agent working within an explicitly delegated modeling
protocol. It supplies a generic process, not a target answer key. Routine
choices within that protocol do not need repeated residue-by-residue sign-off.
All operations stay within the single scope recorded above.
No score, future pose or attractive figure may influence the frozen model.

Use the existing `aidd-single-entry-v2` entry. Do not build a second preparation
pipeline, generate executable configs from preflight, edit dependencies, or
weaken a refusal. Keep original bytes unchanged. `decision-worksheet.blank.json`
is a human-maintained sidecar, **not a product schema, config, approval token
or runtime input**. AiDock does not read it. Its completeness is reviewed by an
independent person/Agent; existing product validators remain authoritative.

## 1. Record scope once, then bind inputs and roles

Record the up-front dispatch/protocol, decision maker and finite budgets in the
compact worksheet. An absent authorization is unresolved, not permission.
Separate public retrieval/redistribution status for each resource and case.
An accessible structure page is not proof of exact ligand availability or
redistribution rights. Record HTTPS endpoint, retrieval date/status, identity,
terms evidence, SHA256 and size. No download or installation is implied here.
An ideal CCD SDF, deposited-instance SDF and previously processed local SDF are
different artifacts even if they describe the same compound. Changed bytes or
chemical state cannot inherit an earlier result.

Record the exact PDB model, author chain(s), reference number **as a string**,
insertion code, residue name and reference altloc. Blank insertion/altloc means
observed blank, never first match. Preserve segment/TER and missing-record
context. Use exact `chain:number[insertion]` residue IDs in state/altloc maps;
the worksheet additionally retains model and residue name to expose ambiguity.
If the file format cannot distinguish the intended source identity, stop.

Distinguish these roles:

- **Original complex:** deposited coordinates and evidence; immutable.
- **Reference chemical authority:** supplied graph, charges/H state and stereo.
  Its ideal coordinates are not the experimental pocket or reference pose.
- **Selected original reference:** exact observed heavy coordinates determine
  the site. Mapping uses original connectivity and authority, not distance-guessed
  bonds, fitting or template coordinates.
- **Docking ligand:** may be that reference for explicit redocking, or a different
  independently supplied state. Same-file reuse is allowed for trusted redocking;
  different roles do not require artificial hash inequality. A different ligand
  must not move the original-reference site or replace its authority.

Keep a portable case directory with `original/`, configs, worksheet, `evidence/`
and a separate existing `staging/` parent. Paths in the worksheet are relative
to this case root; config file paths resolve relative to the config file, not cwd.
Do not include private configuration, credentials or unrelated project history.
Use the validated prefixes supplied with the dispatch, not a system fallback.
Set the following once. Define MODEL, CHAIN, REF_CHAIN, REF_NUMBER, REF_INSERTION,
REF_NAME and REF_ALTLOC from the actual source before preflight. Later RANK is an
available retained rank within the recorded render budget, not a promised count.

```sh
unset PYTHONHOME PYTHONPATH
export PYTHONNOUSERSITE=1
PY=/absolute/validated/docking-prefix/bin/python
PRESENT_PY=/absolute/validated/presentation-prefix/bin/python
CASE=/absolute/fresh-case-root
INPUTS_RUN="$CASE/staging/inputs-001"
NATIVE_RUN="$CASE/staging/native-001"
# Choose the first intended fresh destination once; use NATIVE_RUN if running
# directly without separate inputs staging. The staging parent must exist.
PLAN_RUN="$INPUTS_RUN"
```

## 2. Read-only preflight, then account for every finding

Use the minimal raw-input API before a complete state config exists:

```sh
"$PY" -m aidd_docking preflight --complex "$CASE/original/complex.pdb" \
  --model "$MODEL" --chain "$CHAIN" \
  --reference-chain "$REF_CHAIN" --reference-number "$REF_NUMBER" \
  --reference-insertion "$REF_INSERTION" --reference-name "$REF_NAME" \
  --reference-altloc "$REF_ALTLOC" --authority-sdf "$CASE/original/authority.sdf" \
  > "$CASE/evidence/preflight.json" 2> "$CASE/evidence/preflight.stderr"
```

Set every selector from source evidence. Repeat `--chain` for each selected
chain. Create evidence/staging parent directories explicitly before commands;
the shell redirection writes evidence, whereas preflight itself makes no run
directory or process. Capture the actual exit immediately, even exit2; do not
rerun to manufacture a cleaner report. Default stdout is JSON only. JSON and/or
`--format text` read-only reports are covered by the same scope; do not mix formats
on stdout. An additional readable report is not a molecular retry.
Exit0 means no detected blocker, **not approval**; exit2 means review/block/incomplete;
exit1 means invocation/IO/internal error. Keep stderr, warnings, package identity
and the source hashes, including a failed preflight.

Inventory ligand, components, connectivity, raw site and receptor axes separately.
`NOT_ASSESSED` is not PASS or absence. Source CIP budget exhaustion is not corrupt
SDF: retain its native cause and100000 limit. No larger budget, altered CIP,
metal extension, box expansion or topology guess is allowed here. A diagnostic
protein-only view is not an authorized cleaned receptor.

Read connectivity by individual atom pair. The JSON report keeps the original
LINK, SSBOND, CONECT and MODRES lines, including repeat records, alongside
resolved model, chain, insertion, altloc and symmetry evidence. Only
identity-image, unique, full-occupancy SG endpoints in the selected receptor
enter the standard disulfide route. Put each observed pair in
`receptor.state.disulfides` and declare CYX at both residues in the compact
state overrides. Explicit full template tables use CYX, NCYX or CCYX according
to the declared peptide segments. The prepared manifest binds both directions
of the Meeko polymer bond, the scoring sulfur atom map and residue charge.
Read the source selection receipt for exact omitted identities and reasons.
Keep linked references, unresolved cysteine conformers, modified residues,
glycan attachments and ion contacts blocked where their chemistry is unsupported.
A large reference distance alone does not authorize removal. Use generic
component exclusions only for reviewed noncovalent cosolvents.
Monatomic halides are ions. Halogen atoms within a multi-atom ligand remain
part of that ligand. Cosolvent exclusions and chain selection cannot authorize
ion omission. A reviewed dry omission policy for simple distal counterions
is deferred pending host, symmetry, replay and post-pose clearance validation.
Native retention of N-linked glycans in the pinned scoring model is unsupported.
A dry glycan omission would be a separate scoring projection requiring validated
component extent, retained ASN chemistry and site/interface/symmetry evidence.

Use the compact worksheet's protocol, inputs, preflight_ref and decisions. Rows
record exact target_id, category, observed_evidence, alternatives, choice,
rationale, uncertainty and existing config_field. Cite a report path/issue ID or
raw record and units inline; no artifact-ID graph is required. Cover every finding,
but group routine materially equivalent items (such as ordinary residues under
one explicit preset) with an exact membership rule. Keep local/non-equivalent
exceptions separate. Null stays unknown. An empty array is not examined absence.

### Decision review questions (not new chemistry rules)

| Issue | Evidence and bounded choice | Stop/escalate instead of improvising |
|---|---|---|
| Components, including cosolvents/water/ions | Inspect every instance in selected and omitted chains: role, occupancy, contacts/clashes, links/connectivity and possible pocket/cofactor effects. ≤5 A to observed reference atoms is an attention flag only. Document every proposed omission, including far components; no automatic cosolvent deletion. | A required retained component is unsupported, coordination/covalent role is unresolved, or dry selection would erase an essential role. |
| Altlocs, including every tie | Record complete candidates, occupancies and local context/contact/clash observations; explicitly fill every observed ID in `repair.altloc_choices`. Outside the actual pocket plus attention buffer, complete-backbone candidates with no observed clash/consequential role difference allow routine evidence-based higher-occupancy selection. For an equal-occupancy tie, use a declared deterministic convention ONLY after establishing materially equivalent remote alternatives (for example lexical order of observed labels), retaining the other conformer as low-impact uncertainty. | For exploratory single-model pocket ties use the [decision guide](references/preflight-to-plan.md); escalate when no supported choice is defensible for the requested question, not solely because occupancies tie. Missing backbone and unsupported chemistry still require their existing checks. Label order, occupancy or distance alone never establishes equivalence. |
| Missing atoms | Inspect per-residue/per-altloc `by_altloc`, backbone versus sidechain, original missing records and backend-required inventory. A supported standard sidechain/OXT completion is an explicit modeling assumption; backend atom requirements apply even far from the pocket. | Missing N/CA/C/O in the chosen candidate, unsupported identity/connectivity, or proposed repair needs unsupported backbone/loop work. Do not truncate, delete a residue or relabel missing atoms as repaired. |
| Ionization/tautomer/disulfide | Examine local chemistry, contacts and source evidence; state which observations are unavailable. Explicit HIS/CYS choices remain necessary. A chosen standard preset documents ordinary charge assumptions once; it does not predict pH. | A consequential pocket state remains ambiguous, or the defensible state is not expressible by current templates. No default HIS tautomer or inferred cystine. |
| Termini and gaps | Apply the [fragment-break decision](references/preflight-to-plan.md) for observed-only docking, with explicit fragment endpoints and limitations. Missing geometry cannot be called remote from flank distance. | Required continuity/endpoint state is unsupported, or the missing region leaves a material feature of the requested pocket unresolved. No loop generation, capping or silent charge change in this workflow. |
| Occupancy and modeled atoms | Preserve original values/IDs/coordinates. Positive fractional occupancies still need review. Zero occupancy may use only the existing explicitly selected unobserved-model profile, with warnings. | Negative/>1/nonfinite values or unsupported treatment. Never rewrite to1, delete or describe zero-occupancy model coordinates as experimentally observed. |
| Reference/ligand stereo and rings | Check complete graph, formal/H state, authority interpretation and original-coordinate mapping. Ring size and topology are descriptive. The rigid backend keeps its input ring conformations fixed; it does not sample puckers. | Declared stereo mismatch, unverified mapping, failed preparation/QC or uncertain authority. An ideal-ligand adapter check does not establish a crystal-instance check. |

Preflight is not a comprehensive contact/clash or chemical suitability analysis.
Use retained raw evidence or read-only inspection within the recorded scope for facts
not provided; record method/artifact and actual observations. Do not invent a
contact, clash-free claim or missing-atom position. For routine remote choices,
check local source context rather than treating absent preflight clash fields as
a new permission gate. If a consequential fact remains unresolved, escalate;
an unperformed local check is not evidence of equivalence. Use distances to actual
box extent/reference atoms, not center; missing-loop location stays unknown.
A reviewer must be
able to distinguish observations from assumptions without reading an answer key.

### Continue from a review-required report

When someone asks for the normal known-pocket, rigid, dry workflow, use
[the preflight-to-plan decision guide](references/preflight-to-plan.md) to
resolve routine choices, preserve remaining limitations and map decisions
into the existing worksheet and config. A review-required report tells the
Agent what to investigate. For a full-case request, move on to execution once
the no-execute plan and the handoff checks below pass and the worksheet has
no material unresolved decision. `planned` with empty blockers is not model approval. Ask a focused
question only if investigation leaves a material choice unresolved.

## 3. Map decisions to the existing v2 config

Copy `reviewed-v2.blank.toml` and fill it manually from the worksheet. It is
syntactically valid TOML but deliberately **not runnable**: placeholders, false
confirmations and unresolved fields are not real choices. Do not replace them
with plausible values solely to satisfy a parser. Keep `allow_execute=false`.

| Decision/source | Existing field(s) | Binding/limit |
|---|---|---|
| Original complex | `receptor.path`, `receptor.sha256`, `receptor.selection="complex_protein"`, `receptor.state.source_sha256` | Bind the full original complex in user TOML, not guessed future selected bytes. The existing intake binds selected bytes later. |
| Model/chains/reference | `complex.model`, `complex.chains`, `complex.reference.{chain,number,insertion,name}`, `complex.reference_altloc` | Exact source IDs; `receptor.state.chains` must match selected chain order. |
| Dry workflow and individual nonwater exclusions | `complex.dry_receptor=true`; `complex.exclude_residues=[{instance={chain=...,number=...,insertion=...,name=...},reason=...}]` | `true` is a supported-workflow choice, not proof water is irrelevant. Do not omit protein or selected reference. Linked/unsupported chemistry remains refused even with an exclusion. Reasons refer to reviewed rows. |
| Reference authority | `complex.authority.path`, `.sha256` | Original graph authority, retained independently of docking ligand. |
| Redocking versus another ligand | Redock: `ligand.selection="complex_reference"`, same authority path/hash, `source_intent="sdf_3d_trusted"`; other ligand: `selection="single_molecule"` and its own supported intent/path or SMILES/state/hash; see the [trusted 3D SDF stereo check](references/preflight-to-plan.md) | Redocking inputs validates the original declared authority state before mapping. Input materialization remaps stereo indices to the selected instance and records it; do not prefill invented mapped indices. For SMILES remove path and use smiles, binding exact UTF-8 bytes. |
| Ligand state | `ligand.state.{source_sha256,state_id,stereo,stereo_method,confirmed}` and `job.ligand_state_id` | Confirm only reviewed source state. Accurate labels use `rdkit_accurate_cip_v1`; keys are source indices, not residue numbers or assumed geometry. Empty stereo is valid only after checking that nothing is specified/required. |
| Ordinary receptor state and exceptions | `receptor.state.template_policy.preset`, `.overrides`, `.ionization_confirmed` | Existing compact preset is `standard_charged_v1`, chosen explicitly; routine residues expand into the existing complete table. Overrides use exact IDs and supported **base** variants; do not write ~300 default rows. All HIS/CYS need explicit choices. Existing supported variants include HIS HID/HIE/HIP, CYS CYS/CYX, ASP ASP/ASH, GLU GLU/GLH, LYS LYS/LYN. These are available values, not recommendations. |
| Termini/disulfides | `receptor.state.termini.<chain>.{n,c}`, `.disulfides` | Compact preset accepts explicitly charged endpoints and existing source segments; prefixes derive from recorded topology. CYX needs the matching explicit pair and geometry checks. If this cannot represent the defensible model, stop; do not silently select it. |
| Existing atom-only pocket policy | `repair.mode="pocket_aware"`, `.reason`, `.altloc_choices` | Record the assumption about unmodeled gaps/charged ends and chosen altlocs. The existing planner creates/validates the atom repair plan; it is not permission to reconstruct loops. `strict` has only mode; `approved_plan` has mode/path/sha256 and an already reviewed plan. Remove incompatible keys when changing modes. |
| Zero-occupancy profile, only if explicitly needed | `repair.occupancy_profile="retain_zero_occupancy_as_unobserved_model_v1"` | Otherwise omit. Preserve uncertainty in preparation/results; no occupancy encoding is claimed in PDBQT. |
| One site on original coordinates | `site.method="reference_ligand"`, `.padding=6.0`, `.frame_id`, `.frame_source`, `.confirmed` | Complex intake supplies the selected original reference; do not add a second top-level reference table. Mean/span+padding and0.375 A upward alignment use the existing15–30 A rules; center is not grid-snapped. Freeze the one box; do not redetermine it from a generated/docked ligand. Explicit/selected-residue alternatives remain the existing API and require their own source evidence. |
| Fixed backend intent | `vina.{seed,seed_source,seed_policy,exhaustiveness,num_modes,cpu,energy_range}` | Existing fixed values in blank template are software policy, not a state decision or job authorization. `num_modes` is a maximum, not a guaranteed count. |
| Assumptions and permission | `limitations`; `authorization.allow_execute` | Limitations disclose modeled choices, alternatives and unresolved effects. A confirmed state is not an experimental assertion. Keep false on the modeled config; change only in its single scope-covered derivative. |

For `[ligand.state.stereo]`, verify `preflight.json` →
`axes.ligand.evidence.stereo` (JSON pointer `/axes/ligand/evidence/stereo`)
against the chemical authority. Exact atom keys are `"atom:<i>"`, using zero-based
source molecule indices including explicit H rows, not residue numbers or heavy
ordinals. Exact bond keys are `"bond:<i>-<j>"`, smaller source index first.
Atom values are typically R/S; preserve the actual checked map and method.
Bond values include STEREOE/STEREOZ and supported STEREOCIS/STEREOTRANS if returned;
do not reinterpret enum meanings. Syntax-only comments, not filled decisions:

```toml
[ligand.state.stereo]
# "atom:<i>" = "R"            # Replace i/value from the verified map.
# "bond:<i>-<j>" = "STEREOZ"  # Replace indices/value; do not add absent elements.
```

Do not guess `"0" = "S"` or invent a map when ligand diagnosis is blocked.
For redocking declare source-authority indices; inputs checks them before mapping
to original reference coordinates and records effective indices. Do not edit the
frozen modeled config between inputs and run to substitute remapped keys.
Before freezing, compare the parsed TOML stereo map and `stereo_method` with
the verified map and method for the actual docking ligand (not another
reference molecule); neither comments nor a successful
`plan` establish that the map was populated correctly.

Frame labels or proximity alone do not prove a common frame. Bind original
complex and exact selected reference atoms/connectivity to the mapping receipt.
Keep `inputs/intake.json`'s original versus effective identities; do not overwrite
original hashes with derived ones. No full upstream atom-lineage framework is
required beyond existing selection/maps and the evidence needed for each choice.

## 4. One modeled config, one plan and one authorized derivative

Once decisions are made within the protocol, set the state/site confirmation
booleans truthfully; retain `authorization.allow_execute=false`. This does not
require owner sign-off for every routine residue, but unresolved consequential
rows or unsupported choices block the handoff.

```sh
"$PY" -m aidd_docking plan --config "$CASE/reviewed.no-execute.toml" \
  --run-dir "$PLAN_RUN" \
  > "$CASE/evidence/plan.no-execute.json" 2> "$CASE/evidence/plan.no-execute.stderr"
```

The parent must exist and the run directory must not. Check actual exit/status,
all `site_preparation.blockers`, `required_confirmations`, one `site_intent.site`,
expanded state/segments, selection changes and exact bindings. Plan can refuse
before writing a report; retain stderr as well. `planned` does not chemically
validate graph/stereo, dependencies or future backend execution. No run directory,
native probe or preparation should occur. Never remove blockers to force planned.

Keep that modeled config, decision record and plan immutable before execution.
Create ONE `authorized.toml` under the already recorded scope, differing only at
`authorization.allow_execute` (false→true) and optional `vina.executable` (the
already verified path). Compare parsed TOML values and record exact before/after
fields in worksheet authorized_diff; chemistry, geometry, identities and
limitations cannot change. No second identical plan, third config, new model
confirmation or redundant per-stage freeze is required.

Bind originals, preflight/plan streams and exits, worksheet, modeled config,
authorized derivative/diff, scope and package identity in one external freeze
receipt before execution. Do **not** put a file's own hash inside itself. This
checksum records identity, not chemistry, authorization or authenticity. Add every
actual input/evidence path used; do not include the output receipt itself:

```sh
"$PY" - "$CASE" original/complex.pdb original/authority.sdf \
  decision-worksheet.json reviewed.no-execute.toml authorized.toml evidence/preflight.json \
  evidence/preflight.stderr evidence/plan.no-execute.json evidence/plan.no-execute.stderr \
  > "$CASE/evidence/review.freeze.json" <<'PY'
from pathlib import Path, PurePosixPath
import hashlib, json, sys
root=Path(sys.argv[1]).resolve(); rows=[]
for name in sys.argv[2:]:
    key=PurePosixPath(name)
    if key.is_absolute() or '..' in key.parts:
        raise ValueError('Require explicit relative files')
    path=root.joinpath(*key.parts)
    if any(p.is_symlink() for p in (path,*path.parents)) or not path.is_file():
        raise ValueError('Require regular unsymlinked bound file: '+name)
    data=path.read_bytes()
    rows.append({'relative_path':name,'sha256':hashlib.sha256(data).hexdigest(),'size_bytes':len(data)})
print(json.dumps({'meaning':'byte identity only; not approval','bindings':rows},indent=2))
PY
```

Keep legitimately empty stdout/stderr with their zero size and SHA256(empty);
do not fill or drop logs. Required scientific inputs must be nonempty. Add the
actual scope/package/exit receipts and any additional ligand/evidence paths to
the explicit argument list. Hash all files actually used, not just this example
list. Later outputs get a new evidence receipt, not a retroactively changed model
record. Reuse the same authorized derivative for every covered stage.

Current entry **requires allow_execute=true even for inputs**; the boolean is
not an inputs-only capability token. Follow the up-front scope:

- **Inputs-only scope:** run inputs, review its receipt and stop there.
- **Full-case scope:** stage inputs if requested/useful, then run in a different
  fresh directory, or run directly if separate staging is not requested. Full run
  performs its own inputs stage; it cannot resume an inputs directory. Keep the
  same authorized.toml and finite native budget; proceed to covered presentation
  and ranks without another permission/config/plan cycle.

```sh
# Use this staging command when included in the dispatch's chosen path.
"$PY" -m aidd_docking inputs --config "$CASE/authorized.toml" \
  --run-dir "$INPUTS_RUN" \
  > "$CASE/evidence/inputs.stdout.json" 2> "$CASE/evidence/inputs.stderr"
```

Inputs performs original-coordinate mapping and staging, including chemical
checks; it is not preparation/docking. Use fresh
paths, retain the first failed attempt and stop, with no hidden retry. If it fails
before run.json exists, retain command/exit/stderr and the unchanged authorization
scope. A failed/new attempt needs disposition; an already covered successful
step does not need another routine approval. No silent retry or extra case.

## 5. Review receipts before handing over to any next stage

Review actual persisted files, not stdout alone, and hash them in a new receipt.
For successful inputs-only expect `run.json`: `mode="inputs"`,
`evidence_kind="inputs_only"`, `status="inputs_completed"`, inputs stage
completed, later stages not_attempted, `preparation_attempted=false`, empty
failures and native probe/docking counts0. Counters mean observed orchestration
only; missing/unknown/reported counts never become verified0. Partial/rejected
returned evidence is not accepted evidence. Preserve failures and typed causes.

Cross-check `config.resolved.json`, `config.effective.json` (complex path),
`plan.json`, `inputs/config.toml`, original complex/authority copies,
`inputs/intake.json`, `inputs/reference_selected.pdb`, `inputs/reference.sdf`
and (redocking) `inputs/ligand.sdf`. Verify original hashes, exact model/IDs,
explicit exclusions, graph/stereo mapping, every heavy coordinate, and the same
fixed site center/size/raw_size/expanded_axes before versus after mapping.
Inspect source/effective state expansion and generated repair plan against every
worksheet field. Input staging has **not** performed the planned sidechain/OXT
repair. `inputs/selection.json` is lightweight bookkeeping; a reported optional
sidecar write failure is a warning/not_assessed, not permission to waive required
input identity, mutation, mapping or normalization integrity.

Retain any `inputs/normalization.json`: the supported missing-V2000 marker
insertion is a separately hashed formatting transformation, not graph/state or
coordinate repair. Preserve the original and normalized identities. In redocking,
intake must bind the authority graph/stereo to the **crystal-instance** heavy
coordinates with no fitted/generated/template coordinates. Check fixed-ring
eligibility/provenance for that instance, not merely a prior ideal-SDF result.

For preparation covered by the up-front scope, additionally audit the
actual selected/deleted altloc records, added atoms, preserved original occupancy/
coordinates/IDs, state/termini/templates, atom maps, warnings and fixed-ring
manifest claim against the decisions. Result/native receipts retain the recorded
budgets and same-wheel identity. Keep SDF/PSE≤0.0001 A/axis distinct from
PDBQT/derived-PDB≤0.001 A/axis at their existing representation boundaries.
Input success is not an RMSD, interaction, energy, pose, method or release PASS.

## 6. Stop and report the smallest reproducible gap

If the defensible decision cannot be represented, record exact source hashes,
selector, finding/row, requested choice, existing field/typed refusal, minimal
reproducer and residual scientific risk. Stop that case and ask for a separately
scoped disposition/code task; do not silently substitute structures, delete
components, change state, truncate, enlarge a box, extend CIP or make a new
pipeline. Do not demand another routine approval when delegation already covers
the choice; escalate only the concrete unresolved/scoped issue.

Report these separately: decision autonomy/completeness; data access/rights per
case; software/install identity; inputs/backend attempts; output integrity; and
scientific limitations. Two completed cases, if separately achieved, would show
bounded cross-class functional coverage, not general method validation. Public
claims and final artifacts await exact data and owner gates.

## 7. Covered run, presentation and reopen

For full-case scope, use the same authorized.toml and fresh NATIVE_RUN from the
header. Inputs-only scope ends after section5. Keep the first failed attempt;
no silent retry/retuning, extra case or test-only adapters. Full entry stages its
own inputs; there is no resume/continue command for the previous inputs directory.

```sh
"$PY" -m aidd_docking run --config "$CASE/authorized.toml" \
  --run-dir "$NATIVE_RUN" \
  > "$CASE/evidence/native.stdout.json" 2> "$CASE/evidence/native.stderr"
```

Compare all actual preparation transformations/warnings/added atoms and states
against the worksheet before interpreting scores. Audit execution.json and the
persisted entry receipt independently, retaining UNKNOWN versus reported versus
observed counts and source paths. Vina exit0 alone is not output delivery. Keep
the existing box, graph/state, atom map, coordinate, stereo and geometry gates;
never resize a box or rescore/rebuild a model to rescue output. A blocked/failed
delivery consumes whatever attempt was actually made even when no final bundle
exists. Do not fabricate RMSD or use it as an invented success threshold.

Successful full bundles have the existing seven files: `poses.pdbqt`, `poses.sdf`,
`scores.csv`, `qc.json`, `provenance.json`, `failures.json`, `README.md`. A failed
delivery may be partial: preserve its real inventory/status rather than force
seven files or mask failure. Audit every pose's stable identity, rank, score,
coordinates, QC and warnings; `num_modes` is a maximum and fewer valid poses can
be legitimate. A different chemical state/reference frame leaves RMSD not_assessed.

### All-pose complex file for customer handoff

With matching version0.1.0a5 source/wheel, normal customer delivery
must include `complexes.pdb` for each supported bound-derived result bundle,
alongside unchanged `poses.sdf` and `scores.csv` in the established structures
folder. This is a separate text-only export, outside the seven-file results
directory and independent of present/ProLIF/PyMOL. Retroactive export is optional
when reviewing retained results; it requires no preparation, docking, alignment,
new hydrogen placement or rendering, and uses the existing covered output scope.
It cannot grant permission for a new molecular/native job or overwrite old files.

Use PY with the matching installed package and RDKit available, the exact retained
derived receptor/manifest from this run, and an existing owned output parent:

```sh
# STRUCTURES is the existing structure-folder name in a FRESH delivery sibling.
# VARIANT is the already assigned ligand identity; never infer it from a score.
: "${STRUCTURES:?Set the fresh existing structures directory}"
: "${VARIANT:?Set the existing ligand identity}"
(
set -C  # Refuse overwriting an earlier audit receipt as well as the export.
"$PY" -m aidd_docking export-complexes --bundle "$NATIVE_RUN/results" \
  --receptor "$NATIVE_RUN/preparation/receptor_derived.pdb" \
  --preparation-manifest "$NATIVE_RUN/preparation/preparation_manifest.json" \
  --output "$STRUCTURES/$VARIANT/complexes.pdb" \
  > "$CASE/evidence/complexes-$VARIANT-001.json"
)
```

Keep the same three customer folders and their established names. For an upgrade,
copy the old package byte-for-byte into a fresh sibling, verify every existing
file hash, add each new PDB there and write a fresh zip; never change the old zip,
SDF, scores, figures, sessions or frozen run. Keep detailed audit receipts outside
the clean customer structures folder. Do not point --bundle at a loose delivery
folder containing extra files; use the unchanged retained seven-file bundle.

The export receipt must show actual retained state count, all model/rank/pose IDs
and scores, failed/not_assessed QC counts and original limitations, exact source
hashes and mapped heavy/H versus SDF-only merged carbon-bound H counts. MODEL k
means rank k in scores.csv. It is a rigid pose series, NOT an MD trajectory;
ligand occupancy1.00 is a display placeholder, and original receptor occupancies
and model uncertainty remain meaningful. SDF is graph/bond-order/charge/isotope/
stereo authority, while symmetric CONECT expresses ligand adjacency only once.
Viewers can infer proximity bonds; do not call these new protein-ligand bonds or
interactions. No pose is dropped because its QC is failed or unassessed.

Real viewer acceptance remains separate: load the file once in PyMOL, confirm
the actual number of states and switch through every rank (`frame k`, or state
arrows). Compare all receptor and same-run ligand atom identities/coordinates,
not just rank1; record actual viewer errors and preserve the failed export.
Record display-only TER old/new serial/endpoint audit: collisions may be repaired
for boundary records only, without changing a source file or actual atom/serial.
Ambiguous boundaries, atom collisions and unrepresentable fields remain blockers.

The existing bound-derived reader requirement also applies to export. For
strict/source-only receipts, mark export unsupported/not_attempted and disclose
the customer-handoff limitation. Do not call present/export just to force failure,
rename receptor_source.pdb as derived, re-prepare, or redock to manufacture a
supported artifact. A promised bound derivative missing its bindings is an
integrity failure. Do not silently call that a complete normal customer handoff.

For a completed bundle when presentation is covered, use validated PRESENT_PY
and the same reviewed distribution artifacts. Set RECEPTOR from the actual
preparation manifest. A repair-plan path has receptor_derived.pdb; strict mode
without a repair plan legitimately retains receptor_source.pdb, so no derived
file is expected and preparation is not thereby failed. However, this version's
presentation reader requires a bound receptor_derived_pdb role/output. By static
inspection mark strict/source-only presentation unsupported/not_attempted;
PRESENT_RECEPTOR is the guard if an existing non-bound receptor is supplied,
not an observed runtime result here. Do not call present just to obtain a failure.
Preserve valid preparation/results, and do not
rename/copy source to impersonate a derivative, change provenance, re-prepare or
claim a successful fallback. The following command is for a real bound derived
artifact and proceeds directly within the covered scope, without extra consent.
If a promised derivative is missing, that is an integrity failure.
Verify manifest-bound hash/coordinates and keep output separate:

```sh
# Set from the actual manifest, not file existence alone:
RECEPTOR="$NATIVE_RUN/preparation/receptor_derived.pdb"
# Strict/no-plan source for audit is "$NATIVE_RUN/preparation/receptor_source.pdb";
# it is not a supported present fallback in this version (see capability gap above).
"$PRESENT_PY" -m aidd_docking present --bundle "$NATIVE_RUN/results" \
  --receptor "$RECEPTOR" \
  --preparation-manifest "$NATIVE_RUN/preparation/preparation_manifest.json" \
  --output "$CASE/presentation-001"
```

Do not add hydrogens or prepare another receptor for presentation. `PARTIAL`,
`COMPLETED_WITH_LIMITS` and per-type not_assessed are not overall interaction
PASS. Some retained receptors contain no hydrogens; do not invent donor-H
geometry, relabel proximity as a hydrogen bond, or interpret an absent provider
as no interactions. Open the resulting offline HTML only in an allowed context;
inspect actual pose/score/QC/warning/event synchronization, not file existence.

Set RANK to each retained rank covered by the recorded render budget (for
example1, then2 **if present**); no new per-rank permission is needed:

```sh
"$PRESENT_PY" -m aidd_docking.presentation.figure \
  --presentation "$CASE/presentation-001" --rank "$RANK" \
  --output "$CASE/figure-rank-$RANK-001"
```

The existing figure path saves `scene.pse`, then opens it in a fresh PyMOL
instance, recalls Overview/Pocket, validates cameras and molecular identity/
XYZ/bonds and exports direct PNGs. It is the existing reopen/export mechanism,
not an invented `reopen` CLI. Retain its code identity, actual exit/streams,
`figure.json`, `caption.txt`, `Overview.png`, `Pocket.png`, `composed.png` and
session hashes. Inspect the direct pixels for ligand visibility, source-linked
residue labels, overlap, clipping and pocket depth; process/readback success is
not visual acceptance. Disclose omitted labels and unassessed interaction types.
Independent reopen/visual audit uses the tool context covered by the dispatch
and actual observations; do not self-certify it from this recipe or file existence.

Only within the relevant test scope, retain missing-rank and changed-receptor
negative checks with exact refusals and no publication. Never alter source input
bytes to make a negative pass, call an absent rank an empty successful figure,
or re-render until attractive. Native/scientific, graphical, software and method
verdicts stay separate; preserve known warnings and investigate new ones rather
than blanket-filter them.

## 8. API parity and final handoff

The public Python entry uses the same functions/modes as CLI. These examples
are alternatives to the corresponding command, **not extra authorized attempts**:

```python
from aidd_docking.entry import preflight, run
# Supply the exact observed selectors; no full execution config needed here.
diagnostic = preflight(complex_pdb, model=model, chains=chains,
    reference=reference, reference_altloc=reference_altloc, authority_sdf=authority_sdf)
plan = run(reviewed_no_execute_config, fresh_run_directory, mode="plan")
# Within the recorded scope, same authorized config; distinct fresh destinations.
staged = run(authorized_config, fresh_inputs_directory, mode="inputs")
# Full-case scope uses the same config with mode="execute", NOT mode="run".
# executed = run(authorized_config, fresh_native_directory, mode="execute")
```

For existing output only, the public presentation API is
`from aidd_docking.presentation import present` followed by
`present(bundle, receptor, fresh_output, preparation_manifest=manifest)`.
It uses the same up-front analysis/output scope and integrity gates.
The matching text-only all-rank API (alternative to that export CLI, not another
molecular attempt) is:

```python
from aidd_docking.presentation import export_complexes
receipt = export_complexes(bundle, receptor, fresh_complexes_pdb,
                           preparation_manifest=manifest)
```

It writes exactly one fresh PDB and returns the audit dict; it leaves the seven
results and present artifacts unchanged. Preserve the receipt with the handoff.
No config field selects user dynamic imports, private adapters or a fallback.

For a full job, lead with the actual retained poses and scores, QC status
(including checks not assessed), and links to the structure files and any
supported visualization that was produced. State which receptor and site
were used, what was repaired or left unresolved, and which interpretations
those choices limit. An exploratory model and its scores do not establish
experimental binding or affinity. If a promised output failed or is
unsupported, identify it and deliver only the verified artifacts.

Keep the audit evidence with the handoff: matching source/skill/template and
installed wheel identities, public
versus retained-only input status **per case**, all immutable decisions/configs,
permission/budget receipts, commands/actual exits/warnings, failed attempts,
source-to-selected/effective/prepared/pose maps, stage-specific statuses and
the precise remaining blockers. A fresh operator should find this skill from
the source README, read it offline, then act only within current authority.
Do not claim that an unread or unavailable skill was automatically loaded by pip.
