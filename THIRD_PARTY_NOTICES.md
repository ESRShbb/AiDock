# Distribution boundary
AiDock code is provided under the root MIT LICENSE. The embedded first-party presentation assets retain their license in src/aidd_docking/presentation/assets/LICENSE. Conda specifications list external packages, not copies of those packages. No Vina binary, Conda environment, Meeko wheel or PyMOL installation is vendored. The source/sdist includes explicitly inventoried public structural regression fixtures under tests/fixtures/cross_target; their provenance, hashes and data-policy context are in DATA.md and the fixture INDEX. Those data are separate from the software MIT license. The exact private/local P38 ligand authority and private campaign evidence are not release payload. Inspect actual wheel/sdist members before asserting an artifact inventory. External tools/libraries retain their respective upstream licenses. See the exact package builds in environment/*.explicit and the license metadata in installed packages. Principal externally provided components include AutoDock Vina, Meeko, PDBFixer/OpenMM, RDKit, gemmi, MDAnalysis, ProLIF, Pillow and open-source PyMOL. Do not infer permission to redistribute separate binaries/data from AiDock's MIT license.


# Embedded frozen residue reference data

Scope: `src/aidd_docking/preparation/_model_topology.py`. These upstream
data are separate from AiDock's original code under the root MIT LICENSE.

## PDBFixer1.12.0 template coordinate excerpts

Origin: OpenMM/PDBFixer1.12.0 (upstream release tag `v1.12`),
`pdbfixer/templates/{residue}.pdb`. Versioned source and notice:
https://github.com/openmm/pdbfixer/tree/v1.12/pdbfixer/templates and
https://github.com/openmm/pdbfixer/blob/v1.12/LICENSE.

Residue files: ALA, ARG, ASN, ASP, CYS, GLN, GLU, GLY, HIS, ILE, LEU, LYS, MET, PHE, PRO, SER, THR, TRP, TYR, VAL.
The excerpts contain the available named N/CA/C/CB Cartesian coordinates
for alpha templates, plus CA/CB/CG1/CG2 for ILE and CA/CB/CG2/OG1 for THR
beta templates. Coordinates are unchanged and original template SHA256
values remain in the embedded table. No template hydrogen coordinates or
whole upstream package are bundled. Installed1.12.0 distribution metadata
identifies MIT and supplies the exact notice below; the inspected template
files have no separate header terms.

```text
This is part of the OpenMM molecular simulation toolkit.
See https://openmm.org/development.

Portions copyright (c) 2013-2025 Stanford University and the Authors.
Authors: Peter Eastman
Contributors:

Permission is hereby granted, free of charge, to any person obtaining a
copy of this software and associated documentation files (the "Software"),
to deal in the Software without restriction, including without limitation
the rights to use, copy, modify, merge, publish, distribute, sublicense,
and/or sell copies of the Software, and to permit persons to whom the
Software is furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
THE AUTHORS, CONTRIBUTORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
USE OR OTHER DEALINGS IN THE SOFTWARE.
```

## Amber-derived named heavy connectivity

Origin: OpenMM8.6.1 `openmm/app/data/amber14/protein.ff14SB.xml`,
https://github.com/openmm/openmm/blob/8.6.1/wrappers/python/openmm/app/data/amber14/protein.ff14SB.xml.
Inspected XML SHA256:
`d9f9779c09d67cd5f8bc657692f174ffab14c469dfd06d560ac1899fa7e976b8`.
Its source record identifies `leaprc.protein.ff14SB`, AmberTools17.6,
MD5 `2fbe80b999846068f2a1b6f3c50fcbb9`, generated2018-03-02. The XML
cites Maier et al. (2015), ff14SB, J. Chem. Theory Comput.11,3696–3713,
DOI https://doi.org/10.1021/acs.jctc.5b00255.

The transformation extracts heavy atom names/elements and sorted undirected
named bonds, covering20 residue graphs (167 named heavy atoms,153 bonds).
No Amber charges, masses, force constants, equilibrium distances/angles,
torsion coefficients or Lennard-Jones parameters are embedded. Identical
heavy graphs can match several protonation templates; these graphs alone
do not identify chemical state. Numeric coordinate excerpts described
above are separately from PDBFixer, not Amber energy parameters.

The official Amber2017 Reference Manual (covers Amber16/AmberTools17),
https://ambermd.org/doc12/Amber17.pdf, p.15 distinguishes force-field data
from program licenses and states that the force fields are public domain.
Section3.1.1, p.34 explicitly identifies `leaprc.protein.ff14SB` and its
`amino12.lib`, `amino12nt.lib`, `amino12ct.lib` topology libraries.
The developers'2023 AmberTools paper, DOI
https://doi.org/10.1021/acs.jcim.3c01153 (Overview of Amber and AmberTools),
likewise states: "The Amber force fields are in the public domain and are
distributed with AmberTools." That paper explicitly includes ff14SB
(Maier et al.2015) among the discussed protein force fields.

These are recorded upstream statements, not an assignment of MIT to
Amber data or legal clearance of this release. The XML supplies no
separate file-level permission. Its original AmberTools17.6 per-directory
README/license files have not been obtained or independently checked.
Neither OpenMM application-code MIT nor absence of binaries establishes
permission for these data. Any applicable conflicting upstream terms remain
controlling; the original file-level terms remain subject to verification.
