"""Coordinate-derived stereo, explicit bond-reference QC and bounded no-fit RMSD."""
from __future__ import annotations

from dataclasses import asdict
import math
from time import monotonic

from aidd_docking.backends.vina_native import (
    BOX_BOUNDARY_TOLERANCE_ANGSTROM, BOUNDARY_ARITHMETIC_EPSILON_ANGSTROM,
)
from ._chemistry import chem, chemical_key, coordinates
from .contracts import (
    BOND_DEVIATION_ANGSTROM, RECEPTOR_CONTACT_ANGSTROM, MAX_SYMMETRY_MATCHES,
    MAX_RMSD_HEAVY_ATOMS, STEREO_DEGENERACY_EPSILON, CommonFrame, check,
)


def _sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def _dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def _cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def _norm(a):
    return math.sqrt(_dot(a,a))


def _stereo_state(mol):
    from aidd_docking.preparation.stereo import accurate_cip_copy
    mol=accurate_cip_copy(mol)
    result={("atom",a.GetIdx()):a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")}
    for bond in mol.GetBonds():
        if str(bond.GetStereo())=='STEREONONE':continue
        # Accurate CIP labels use priority, while CIS/TRANS enums describe the
        # selected carriers. They are not interchangeable without ranking.
        label=bond.GetProp('_CIPCode') if bond.HasProp('_CIPCode') else None
        result[("bond",bond.GetIdx())]='STEREO'+label if label in ('E','Z') else 'UNRESOLVED_'+str(label or bond.GetStereo())
    return result


def stereo_qc(template, pose):
    """Infer on a separate copy with ALL copied tags/directions removed first."""
    Chem = chem()
    expected = _stereo_state(Chem.Mol(template))
    inferred = Chem.Mol(pose)
    Chem.RemoveStereochemistry(inferred)
    for atom in inferred.GetAtoms():
        if atom.HasProp("_CIPCode"):
            atom.ClearProp("_CIPCode")
    Chem.AssignStereochemistryFrom3D(inferred, confId=-1, replaceExistingTags=True)
    from aidd_docking.preparation.stereo import accurate_cip_copy
    inferred=accurate_cip_copy(inferred)
    observed = _stereo_state(inferred)
    xyz = coordinates(inferred)
    findings, missing, details = [], [], []
    potential = list(Chem.FindPotentialStereo(Chem.Mol(template)))
    for item in potential:
        kind = str(item.type)
        key = ("atom" if kind == "Atom_Tetrahedral" else "bond", int(item.centeredOn))
        if kind not in {"Atom_Tetrahedral", "Bond_Double"} or key not in expected:
            missing.append({"element":list(key), "reason":"required_state_unspecified_or_unsupported"})
    for (kind,index), state in expected.items():
        degenerate = False
        if kind == "atom":
            neighbors = [a.GetIdx() for a in template.GetAtomWithIdx(index).GetNeighbors()]
            sulfur_three=(len(neighbors)==3 and template.GetAtomWithIdx(index).GetAtomicNum()==16)
            if (len(neighbors)!=4 and not sulfur_three) or state not in {"R", "S"}:
                degenerate = True
            else:
                base = xyz[index] if sulfur_three else xyz[neighbors[0]]
                vectors = [_sub(xyz[n],base) for n in (neighbors if sulfur_three else neighbors[1:])]
                denominator = math.prod(_norm(v) for v in vectors)
                volume = abs(_dot(vectors[0],_cross(vectors[1],vectors[2])))
                degenerate = denominator == 0 or volume/denominator <= STEREO_DEGENERACY_EPSILON
        else:
            bond = template.GetBondWithIdx(index)
            substituents = list(bond.GetStereoAtoms())
            if state not in {"STEREOE", "STEREOZ"} or len(substituents) != 2:
                degenerate = True
            else:
                a,b = bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
                axis = _sub(xyz[b],xyz[a])
                length2 = _dot(axis,axis)
                if length2 == 0:
                    degenerate = True
                else:
                    vectors = [_sub(xyz[substituents[0]],xyz[a]),_sub(xyz[substituents[1]],xyz[b])]
                    projections = [tuple(v[i]-axis[i]*_dot(v,axis)/length2 for i in range(3)) for v in vectors]
                    lengths = [_norm(v) for v in projections]
                    degenerate = (min(lengths) <= STEREO_DEGENERACY_EPSILON or
                                  abs(_dot(*projections))/math.prod(lengths) <= STEREO_DEGENERACY_EPSILON)
        actual = observed.get((kind,index))
        detail = {"kind":kind, "authoritative_index":index, "expected":state, "coordinate_observed":actual}
        details.append(detail)
        if degenerate or actual is None:
            missing.append({**detail, "reason":"coordinate_stereo_degenerate_or_unassigned"})
            if kind == "atom":
                inferred.GetAtomWithIdx(index).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
                if inferred.GetAtomWithIdx(index).HasProp("_CIPCode"):
                    inferred.GetAtomWithIdx(index).ClearProp("_CIPCode")
            else:
                inferred.GetBondWithIdx(index).SetStereo(Chem.BondStereo.STEREONONE)
        elif actual != state:
            findings.append(detail)
    status = "fail" if findings else "not_assessed" if missing else "pass"
    reason = "coordinate_stereo_contradiction" if findings else "required_stereo_unresolved" if missing else "coordinate_stereo_agrees_or_no_required_stereo"
    return check(status,reason,elements=details,contradictions=findings,unresolved=missing,
                 method="clear_copied_stereo_then_AssignStereochemistryFrom3D_on_copy",
                 cip_method="rdkit_accurate_cip_v1",
                 three_neighbor_sulfur="normalized neighbor vectors about sulfur; no fourth atom fabricated",
                 degeneracy_rule={"normalized_tetrahedral_volume_epsilon":STEREO_DEGENERACY_EPSILON,
                                  "double_bond_projection_min_angstrom":STEREO_DEGENERACY_EPSILON,
                                  "double_bond_min_absolute_projection_cosine":STEREO_DEGENERACY_EPSILON}), inferred


def bond_reference(template):
    xyz = coordinates(template)
    result = []
    for bond in template.GetBonds():
        a,b = bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
        length = math.dist(xyz[a],xyz[b])
        if length <= 0 or not math.isfinite(length):
            raise ValueError("Authoritative SDF has collapsed/nonfinite reference bonds")
        result.append({"atoms":[a,b],"bond_order":str(bond.GetBondType()),"reference_length_angstrom":length})
    return result


def pose_qc(template, pose, origins, reference_bonds, pose_atoms, receptor_atoms, job, native_qc, rank):
    xyz = coordinates(pose)
    same_atoms = [(a.GetAtomicNum(),a.GetFormalCharge()) for a in template.GetAtoms()] == [
        (a.GetAtomicNum(),a.GetFormalCharge()) for a in pose.GetAtoms()]
    same_bonds = [(b.GetBeginAtomIdx(),b.GetEndAtomIdx(),str(b.GetBondType())) for b in template.GetBonds()] == [
        (b.GetBeginAtomIdx(),b.GetEndAtomIdx(),str(b.GetBondType())) for b in pose.GetBonds()]
    identity = check("pass" if same_atoms and same_bonds else "fail", "authoritative_atom_elements_charges_and_bonds_preserved" if same_atoms and same_bonds else "topology_changed",
                     atom_count=pose.GetNumAtoms(),heavy_atom_count=pose.GetNumHeavyAtoms())
    stereo, inferred = stereo_qc(template,pose)
    generated = {row["authoritative_index"] for row in origins if row["origin"]=="constructed_nonpolar_h"}
    lengths=[]
    for reference in reference_bonds:
        a,b = reference["atoms"]
        length = math.dist(xyz[a],xyz[b])
        delta = abs(length-reference["reference_length_angstrom"])
        lengths.append({**reference,"pose_length_angstrom":length,"absolute_deviation_angstrom":delta,
                        "constructed_h_model_dependent":a in generated or b in generated,
                        "status":"pass" if delta <= BOND_DEVIATION_ANGSTROM else "fail",
                        "reason":"within_explicit_reference_deviation" if delta <= BOND_DEVIATION_ANGSTROM else "exceeds_explicit_reference_deviation"})
    bonds = check("fail" if any(v["status"]=="fail" for v in lengths) else "pass",
                  "explicit_authoritative_sdf_per_bond_reference_assumption",deviation_limit_angstrom=BOND_DEVIATION_ANGSTROM,
                  lengths=lengths,scope="includes constructed-H bonds, whose lengths are model-dependent; no universal ideal or optimization")
    overruns = [v for v in native_qc["raw_boundary_violations"] if v["model"]==rank]
    box = check("fail" if any(v["exceeds_tolerance"] for v in overruns) else "pass",
                "heavy_atoms_checked_in_retained_job_box",raw_overruns=overruns,
                tolerance_angstrom=BOX_BOUNDARY_TOLERANCE_ANGSTROM,
                arithmetic_epsilon_angstrom=BOUNDARY_ARITHMETIC_EPSILON_ANGSTROM,
                center=[float(getattr(job,"center_"+a)) for a in "xyz"],size=[float(getattr(job,"box_"+a)) for a in "xyz"])
    ligand_heavy=[a for a in pose_atoms.values() if a.element!="H"]
    receptor_heavy=[a for a in receptor_atoms.values() if a.element!="H"]
    if not receptor_heavy:
        contact=check("not_assessed","receptor_has_no_heavy_atoms")
    else:
        closest = min((math.dist(a.xyz,b.xyz),a.serial,b.serial) for a in ligand_heavy for b in receptor_heavy)
        contact=check("fail" if closest[0]<RECEPTOR_CONTACT_ANGSTROM else "pass","coarse_heavy_atom_distance_flag_only",
                      minimum_distance_angstrom=closest[0],ligand_serial=closest[1],receptor_serial=closest[2],
                      minimum_allowed_angstrom=RECEPTOR_CONTACT_ANGSTROM,
                      scope="not van-der-Waals, interaction, metal, receptor suitability or medicinal-chemistry acceptance")
    return {"identity":identity,"stereo":stereo,"bond_lengths":bonds,"box":box,"receptor_contact":contact}, inferred


def frame_check(frame, site, receptor_sha256, reference_sha256):
    if not isinstance(frame,CommonFrame):
        return check("not_assessed","common_frame_provenance_not_supplied")
    data=asdict(frame)
    if any(type(v) is not str or not v.strip() for v in data.values()):
        return check("not_assessed","common_frame_provenance_incomplete",declaration=data)
    hashes=(receptor_sha256,reference_sha256,frame.receptor_sha256,frame.reference_sha256)
    if any(type(v) is not str or len(v)!=64 or any(c not in "0123456789abcdef" for c in v) for v in hashes):
        return check("not_assessed","actual_or_declared_frame_hash_invalid",declaration=data)
    pose_fields=("site_source","receptor_sha256","frame_id","frame_source")
    if not isinstance(site,dict):
        return check("not_assessed","retained_site_provenance_missing",declaration=data,required_fields=list(pose_fields))
    missing=[key for key in pose_fields if type(site.get(key)) is not str or not site[key].strip()]
    if missing:
        return check("not_assessed","retained_site_pose_provenance_incomplete",declaration=data,required_fields=missing)
    if site["site_source"] not in {"explicit","reference_ligand"}:
        return check("not_assessed","retained_site_source_unsupported",declaration=data)
    if site["receptor_sha256"]!=receptor_sha256:
        return check("not_assessed","retained_site_receptor_hash_mismatch",declaration=data,
                     required_action="Bind the site to the actual prepared receptor bytes")
    if (frame.pose_frame_id!=frame.reference_frame_id or frame.pose_frame_id!=site["frame_id"] or
        frame.pose_frame_source!=site["frame_source"] or
        frame.receptor_sha256!=receptor_sha256 or frame.reference_sha256!=reference_sha256):
        return check("not_assessed","common_frame_binding_mismatch",declaration=data)
    reference_fields=("reference_sha256","reference_frame_id","reference_frame_source",
                      "reference_format","reference_coordinates","reference_atom_count")
    missing=[key for key in reference_fields if key not in site]
    if missing:
        return check("not_assessed","retained_site_reference_provenance_incomplete",declaration=data,required_fields=missing)
    coords=site["reference_coordinates"]
    count=site["reference_atom_count"]
    if site["reference_sha256"] is None:
        # Canonical explicit sites may have NO bound reference. An independently
        # supplied reference still needs the complete CommonFrame evidence above.
        # Missing fields or partial reference claims are not an unbound-site fallback.
        if (site["site_source"]!="explicit" or any(site[key] is not None for key in
            ("reference_frame_id","reference_frame_source","reference_format")) or
            not isinstance(coords,(list,tuple)) or len(coords)!=0 or type(count) is not int or count!=0):
            return check("not_assessed","retained_site_reference_binding_incomplete",declaration=data,
                         required_action="Supply a complete bound reference or canonical explicit-site absence metadata")
        return check("pass","supplied_hash_bound_common_frame_assumption_not_distance_proof",declaration=data)
    if site["reference_sha256"]!=reference_sha256:
        return check("not_assessed","retained_site_reference_hash_mismatch",declaration=data,
                     required_action="Bind the site to the actual reference; do not bypass a conflicting claim")
    missing=[key for key in ("reference_frame_id","reference_frame_source")
             if type(site[key]) is not str or not site[key].strip()]
    if missing:
        return check("not_assessed","retained_reference_frame_provenance_incomplete",declaration=data,required_fields=missing)
    if (site["reference_format"] not in ("pdb","sdf") or not isinstance(coords,(list,tuple)) or
        type(count) is not int or count<=0 or count!=len(coords)):
        return check("not_assessed","retained_site_reference_binding_incomplete",declaration=data,
                     required_action="Supply the retained reference format, coordinates and matching atom count")
    for index,point in enumerate(coords):
        try:
            valid=(isinstance(point,(list,tuple)) and len(point)==3 and
                   all(type(v) in (int,float) and math.isfinite(v) for v in point))
        except OverflowError:
            valid=False
        if not valid:
            return check("not_assessed","retained_reference_coordinate_invalid",declaration=data,
                         coordinate_index=index,
                         required_action="Supply each retained reference coordinate as three finite int/float numbers, not booleans or strings")
    if (frame.reference_frame_id!=site["reference_frame_id"] or
        frame.reference_frame_source!=site["reference_frame_source"]):
        return check("not_assessed","retained_reference_frame_provenance_mismatch",declaration=data)
    return check("pass","supplied_hash_bound_common_frame_assumption_not_distance_proof",declaration=data)


def no_fit_rmsd(pose, reference, *, frame, stereo_status="pass", max_matches=MAX_SYMMETRY_MATCHES):
    """Minimum over COMPLETE stereo-preserving mappings; never fit/mutate inputs.

    pass means calculation gates passed, not pose accuracy (there is no threshold).
    """
    metadata={"method":"heavy_exact_graph_stereo_symmetry_min_no_fit", "fit":False,
              "max_matches":max_matches,"max_heavy_atoms":MAX_RMSD_HEAVY_ATOMS,
              "acceptance_threshold":None,"frame":frame}
    def unavailable(reason,**details):
        return check("not_assessed",reason,value_angstrom=None,**metadata,**details)
    if frame["status"]!="pass":
        return unavailable(frame["reason"])
    if stereo_status!="pass":
        return unavailable("pose_required_stereo_unresolved_or_contradicted")
    if type(max_matches) is not int or not 1<=max_matches<=MAX_SYMMETRY_MATCHES:
        return unavailable("unsupported_symmetry_search_bound")
    Chem=chem()
    pose_stereo,pose_observed=stereo_qc(pose,pose)
    if pose_stereo["status"]!="pass":
        return unavailable("pose_coordinate_stereo_unresolved_or_contradicted",pose_stereo=pose_stereo)
    ref_stereo, ref_observed=stereo_qc(reference,reference)
    if ref_stereo["status"]!="pass":
        return unavailable("reference_coordinate_stereo_unresolved_or_contradicted",reference_stereo=ref_stereo)
    p,r = Chem.RemoveHs(Chem.Mol(pose_observed)),Chem.RemoveHs(Chem.Mol(ref_observed))
    # RDKit may retain a stereo-defining H (for example an imine H). Do not
    # silently include it in heavy-only RMSD or erase its required stereo.
    if any(atom.GetAtomicNum()==1 for mol in (p,r) for atom in mol.GetAtoms()):
        return unavailable("unsupported_stereo_hydrogen_retained_by_heavy_projection")
    if not reference.GetConformer().Is3D():
        return unavailable("reference_is_not_a_supplied_3d_conformer")
    if p.GetNumAtoms()>MAX_RMSD_HEAVY_ATOMS or r.GetNumAtoms()>MAX_RMSD_HEAVY_ATOMS:
        return unavailable("heavy_atom_search_bound_exceeded")
    if p.GetNumAtoms()!=r.GetNumAtoms() or p.GetNumBonds()!=r.GetNumBonds() or chemical_key(p)!=chemical_key(r):
        return unavailable("reference_chemical_state_graph_or_stereo_differs")
    start=monotonic()
    matches=p.GetSubstructMatches(r,useChirality=True,uniquify=False,maxMatches=max_matches+1)
    if len(matches)>max_matches:
        return unavailable("symmetry_enumeration_exhausted_bound",matches_observed=len(matches))
    if not matches:
        return unavailable("no_complete_stereo_preserving_correspondence")
    pxyz,rxyz=coordinates(p),coordinates(r)
    scored=[]
    for match in matches:
        if len(match)!=r.GetNumAtoms() or len(set(match))!=len(match):
            return unavailable("incomplete_atom_correspondence")
        def atom_state(atom):
            return (atom.GetAtomicNum(),atom.GetFormalCharge(),atom.GetTotalNumHs(includeNeighbors=True),
                    atom.GetIsAromatic(),atom.GetIsotope())
        if any(atom_state(r.GetAtomWithIdx(i))!=atom_state(p.GetAtomWithIdx(j)) for i,j in enumerate(match)):
            continue
        value=math.sqrt(sum(math.dist(rxyz[i],pxyz[j])**2 for i,j in enumerate(match))/len(match))
        if not math.isfinite(value):
            return unavailable("nonfinite_rmsd")
        scored.append((value,tuple(match)))
    if not scored:
        return unavailable("no_complete_state_preserving_correspondence")
    value,match=min(scored)
    return check("pass","calculation_completed_no_pose_acceptance_threshold",value_angstrom=value,
                 **metadata,mapping_reference_heavy_to_pose_heavy=list(match),
                 mappings_enumerated=len(scored),candidate_mappings_enumerated=len(matches),enumeration_complete=True,
                 elapsed_seconds=monotonic()-start)


def unobserved_model_context(model, pose_atoms, receptor_atoms):
    """Informational supplied-model distances, separate from every QC/score gate."""
    if model is None:return None
    from aidd_docking.preparation._keys import residue_key
    ligand=[a for a in pose_atoms.values() if a.element!='H']
    rows=[]
    for residue in model['residues']:
        serials=[a['pdbqt_serial'] for a in model['atoms'] if residue_key(*a['key'][:3])==residue['residue']]
        atoms=[receptor_atoms[s] for s in serials if s in receptor_atoms]
        distance=min((math.dist(a.xyz,b.xyz) for a in ligand for b in atoms),default=None)
        complete=len(atoms)==len(serials) and bool(ligand) and bool(serials)
        rows.append({'residue':residue['residue'],'minimum_heavy_distance_angstrom':distance if complete else None,
                     'within_4_angstrom':distance<=4.0 if complete else None,
                     'pocket_local_model_uncertainty':residue['pocket_local_model_uncertainty']})
    return {'status':'informational','profile':model['profile'],'cutoff_angstrom':4.0,
            'affects_score':False,'affects_qc_status':False,'residues':rows,
            'scope':'distances to supplied zero-occupancy model positions, not experimentally observed contacts or reliable pocket geometry'}
