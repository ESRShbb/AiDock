# BRD4 public quickstart inputs — decisions still required

Use the [generic AiDock skill](../../skills/aidock/SKILL.md) with the blank
worksheet/config here. This recipe gives public resource identities, **no
receptor exclusions, altloc choices, repair approvals or state answer key**.
It is not a runnable case or a completed native/release acceptance claim.

The bounded anonymous acquisition check recorded two HTTP200 reads per resource
on 2026-11-24 UTC with identical full bytes, matching the retained source hashes:

| Role / local name | Official HTTPS endpoint | SHA256 | Bytes |
|---|---|---|---:|
| Original complex / `original/complex.pdb` | https://files.rcsb.org/download/3P5O.pdb | `bdb7896d73822aba8aaeceec90f2834e6f368f43c0f658556392586393d0996a` | 147339 |
| Chemical authority / `original/authority.sdf` | https://files.rcsb.org/ligands/download/EAM_ideal.sdf | `069be82d4f51515b7e940546d363d4d833db4be2ce3ffcafb9c95229634fd9f9` | 3671 |

Acquire only within the operator's explicit data-access scope; record URL,
date/status, all actual bytes, size and hash. If a response differs, keep it and
stop for input disposition. Do not silently normalize/download-until-matching or
declare a changed chemical state equivalent. Fresh Linux retrieval/install and
full case acceptance remain pending; this is bounded prior acquisition evidence.

The deposited ligand identity is model1, author chainA, number`"1"`, blank
insertion/altloc, componentEAM (label-asymB). Confirm it in the actual PDB before
using the generic preflight command; do not substitute labelB for authorA.
The PDB defines bound coordinates and CONECT evidence. The CCD SDF defines
chemical graph/state authority; its ideal coordinates must not define the pocket
or be copied onto the crystal instance. Native evidence for ideal EAM is not
native evidence for this crystal-instance pathway. Keep the recorded RDKit
dimensional-tag warning if encountered; do not suppress it or rewrite raw bytes.

The optional model-server instance SDF endpoint
`https://models.rcsb.org/v1/3p5o/ligand?auth_asym_id=A&auth_seq_id=1&label_asym_id=B&model_nums=1&encoding=sdf`
has dynamic job/timing metadata. In the two recorded reads the molfile blocks
matched each other but the **whole-file hashes differed**, and neither whole file
matched the historical local instance file. No stable full hash is promised.
This quickstart does not need that response: use the PDB plus CCD authority and
existing checked original-coordinate mapping. If an operator separately uses an
instance response, retain/bind its actual entire bytes; do not invent a matching
full hash or remove metadata to impersonate old evidence.

Rights/source context: the recorded data-access review cites
[wwPDB usage policy](https://www.wwpdb.org/about/usage-policies) and
[RCSB policies](https://www.rcsb.org/pages/policies) for archive/programmatic data
CC0 terms and encourages attribution of structure authors. Respect provider
restrictions for integrated external data. This is not a relicensing claim for
locally processed ligand files. Exact source/data/rights and final artifacts
still receive the release owner's review.

**P38 is retained-only same-version regression.** Its deposited PDB is public,
but anonymous acquisition of the exact separate local ligand authority used in
the retained regression was not demonstrated. CCD ideal/instance responses did
not establish byte/state equivalence to that authority. Do not market two public
quickstarts, replace its template/input, or ship that local authority/history
based on this recipe.
