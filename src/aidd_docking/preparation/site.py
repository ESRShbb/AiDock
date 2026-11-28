"""Geometry-only site definitions and digest-bound downstream handoff records.

No scientific toolkit or legacy runtime imports. Padding follows the parent
stage0 idea; blind whole-protein autobox is deliberately unsupported.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import json
import math
import re

from aidd_docking.backends.contracts import BackendJob
from aidd_docking.backends.vina import round_vina_edge, require_vina_grid_box
from aidd_docking.core.digests import sha256_bytes
from .contracts import PreparationError, digest
from ._pdb_element import pdb_element

DEFAULT_PADDING = 6.0
MIN_COMPUTED_EDGE = 15.0
MAX_EDGE = 30.0
MIN_REFERENCE_MARGIN = 2.0
MAX_REFERENCE_CONTACT = 6.0  # Strictly less than 6 A, not inclusive.
BOUNDARY_TOLERANCE = 1e-9  # Arithmetic only; never a geometry relaxation.
MIN_RECEPTOR_ATOMS_INSIDE = 1


def _refuse(code, message):
    raise PreparationError(code, message, stage='site')


def _triple(value):
    if not isinstance(value, (tuple, list)) or len(value) != 3:
        _refuse('SITE_INVALID', 'Supply a finite numeric triple')
    if any(type(v) not in (int, float) or not math.isfinite(v) for v in value):
        _refuse('SITE_INVALID', 'Coordinates and dimensions must be finite numbers, not booleans')
    return tuple(float(v) for v in value)


def _sha(value):
    if type(value) is not str or not re.fullmatch('[0-9a-f]{64}', value):
        _refuse('SITE_INVALID', 'Bind the exact prepared receptor/reference SHA256')


def _text(value):
    if type(value) is not str or not value.strip():
        _refuse('SITE_FRAME_REQUIRED', 'Supply frame ID and its provenance/assumption source')


def reference_heavy_coordinates(data: bytes, format='sdf'):
    """Read ONE SDF V2000 molecule or ONE PDB ligand, without transformations."""
    try:
        rows = data.decode('ascii').splitlines()
        coords = []
        if format == 'sdf':
            records = [part for part in data.decode('ascii').split('$$$$') if part.strip()]
            if len(records) != 1:
                _refuse('SITE_AMBIGUOUS', 'Reference must contain exactly one molecule/conformer')
            if len(rows) < 4 or 'V2000' not in rows[3]:
                _refuse('SITE_REFERENCE_FORMAT', 'Only geometry-only SDF V2000 or PDB is supported; review other formats')
            count = int(rows[3][:3])
            bonds = int(rows[3][3:6])
            if count < 1 or bonds < 0 or len(rows) < 4+count+bonds:
                raise ValueError('incomplete atom table')
            heavy_indices = set()
            for index,line in enumerate(rows[4:4+count]):
                symbol = line[31:34].strip()
                if not re.fullmatch('[A-Z][a-z]?', symbol):
                    raise ValueError('unsupported element')
                xyz = _triple([float(line[a:b]) for a,b in ((0,10),(10,20),(20,30))])
                if symbol not in ('H','D','T'):
                    coords.append(xyz)
                    heavy_indices.add(index)
            adjacency = [set() for _ in range(count)]
            for line in rows[4+count:4+count+bonds]:
                a,b = int(line[:3])-1,int(line[3:6])-1
                if not (0 <= a < count and 0 <= b < count) or a == b:
                    raise ValueError('invalid reference bond indices')
                adjacency[a].add(b);adjacency[b].add(a)
            if heavy_indices:
                seen=set();stack=[min(heavy_indices)]
                while stack:
                    index=stack.pop()
                    if index not in seen:
                        seen.add(index);stack.extend(adjacency[index]-seen)
                if not heavy_indices.issubset(seen):
                    _refuse('SITE_AMBIGUOUS','Reference contains disconnected heavy-atom components; select one ligand')
        elif format == 'pdb':
            starts=[i for i,l in enumerate(rows) if l.startswith('MODEL ')]
            ends=[i for i,l in enumerate(rows) if l.startswith('ENDMDL')]
            if len(starts) > 1:
                _refuse('SITE_AMBIGUOUS', 'Select one reference model/conformer')
            if ((starts and (len(ends)!=1 or starts[0]>=ends[0] or
                 any(l.startswith(('ATOM  ','HETATM')) and not starts[0]<i<ends[0] for i,l in enumerate(rows)))) or
                (ends and not starts)):
                _refuse('SITE_AMBIGUOUS','Reference model boundaries are unresolved')
            residues = set(); names = set()
            for line in rows:
                if not line.startswith(('ATOM  ','HETATM')):
                    continue
                if len(line) < 78:
                    raise ValueError('PDB element columns required')
                if line[16].strip():
                    _refuse('SITE_AMBIGUOUS', 'Resolve reference altlocs explicitly')
                residues.add((line[21],line[22:27]))
                key = (line[21:27],line[12:16])
                if key in names:
                    _refuse('SITE_AMBIGUOUS', 'Duplicate reference atom/model')
                names.add(key)
                xyz = _triple([float(line[a:b]) for a,b in ((30,38),(38,46),(46,54))])
                element = pdb_element(line[76:78])
                if element not in ('H','D','T'):
                    coords.append(xyz)
            if len(residues) != 1:
                _refuse('SITE_AMBIGUOUS', 'Select one reference ligand/residue')
        else:
            _refuse('SITE_REFERENCE_FORMAT', 'Specify sdf or pdb; no guessed reference format')
        if not coords:
            _refuse('SITE_AMBIGUOUS', 'Reference has no heavy atoms')
        return tuple(coords)
    except PreparationError:
        raise
    except (ValueError, TypeError, UnicodeError, IndexError) as exc:
        _refuse('SITE_REFERENCE_FORMAT', f'Invalid reference geometry: {exc}')


@dataclass(frozen=True)
class SiteDefinition:
    source: str
    center: tuple
    size: tuple
    receptor_sha256: str
    frame_id: str
    frame_source: str
    padding: float | None = None
    reference_sha256: str | None = None
    reference_format: str | None = None
    reference_frame_id: str | None = None
    reference_frame_source: str | None = None
    reference_coordinates: tuple = ()
    raw_size: tuple | None = None
    expanded_axes: tuple = ()
    # v1 remains the general geometry/retained-record contract. New reference
    # generation uses v2; native binding checks alignment for either version.
    schema_id: str = 'aidd-site-definition-v1'

    def __post_init__(self):
        if self.schema_id not in ('aidd-site-definition-v1', 'aidd-site-definition-v2'):
            _refuse('SITE_INVALID', 'Unsupported site definition version')
        if self.source not in ('explicit','reference_ligand'):
            _refuse('SITE_REQUIRED', 'Choose an explicit or reference-ligand site; no blind fallback')
        object.__setattr__(self,'center',_triple(self.center))
        object.__setattr__(self,'size',_triple(self.size))
        _sha(self.receptor_sha256); _text(self.frame_id); _text(self.frame_source)
        if any(v <= 0 for v in self.size):
            _refuse('SITE_INVALID', 'Box edges must be positive')
        if any(v > MAX_EDGE for v in self.size):
            _refuse('SITE_TOO_LARGE', 'An edge exceeds 30 A; review the site, never crop automatically')
        coords = tuple(_triple(x) for x in self.reference_coordinates)
        object.__setattr__(self,'reference_coordinates',coords)
        object.__setattr__(self,'expanded_axes',tuple(self.expanded_axes))
        if any(type(i) is not int or i not in (0,1,2) for i in self.expanded_axes):
            _refuse('SITE_INVALID','Expansion axes must be zero-based integer indices')
        if coords:
            _sha(self.reference_sha256); _text(self.reference_frame_id); _text(self.reference_frame_source)
            if self.reference_format not in ('pdb','sdf'):
                _refuse('SITE_REFERENCE_FORMAT', 'Specify the retained reference format')
            if self.reference_frame_id != self.frame_id:
                _refuse('SITE_FRAME_MISMATCH', 'Declared reference and receptor frame IDs differ')
        elif any(v is not None for v in (self.reference_sha256,self.reference_format,self.reference_frame_id,self.reference_frame_source)):
            _refuse('SITE_INVALID', 'Reference provenance requires actual heavy-atom coordinates')
        if self.source == 'reference_ligand':
            if not coords:
                _refuse('SITE_REQUIRED', 'Reference-ligand source requires one reference')
            if type(self.padding) not in (int,float) or not math.isfinite(self.padding) or self.padding < MIN_REFERENCE_MARGIN:
                _refuse('SITE_INVALID', 'Reference padding must be finite and at least 2 A per side')
            center = tuple(sum(x[i] for x in coords)/len(coords) for i in range(3))
            raw = tuple(max(x[i] for x in coords)-min(x[i] for x in coords)+2*self.padding for i in range(3))
            size = tuple(max(MIN_COMPUTED_EDGE,v) for v in raw)
            axes = tuple(i for i,v in enumerate(raw) if v < MIN_COMPUTED_EDGE)
            if self.schema_id == 'aidd-site-definition-v2':
                size = tuple(round_vina_edge(v) for v in size)
                axes = tuple(i for i,v in enumerate(raw) if size[i] > v)
                if any(v > MAX_EDGE for v in size):
                    _refuse('SITE_TOO_LARGE', 'Aligned edge exceeds 30 A; never crop the site')
            if self.center != center or self.size != size or tuple(self.raw_size or ()) != raw or tuple(self.expanded_axes) != axes:
                _refuse('SITE_INVALID', 'Computed box/expansion disagrees with reference geometry and padding')
            object.__setattr__(self,'raw_size',raw); object.__setattr__(self,'expanded_axes',axes)
        elif self.padding is not None or self.raw_size is not None or self.expanded_axes:
            _refuse('SITE_INVALID', 'Explicit dimensions are never silently expanded or assigned padding')
        if self.schema_id == 'aidd-site-definition-v2':
            try:
                require_vina_grid_box(self.size)
            except ValueError as exc:
                _refuse('SITE_GRID_UNALIGNED', str(exc))

    def to_dict(self):
        payload = {'schema_id':self.schema_id,'site_source':self.source,
            'center':list(self.center),'size':list(self.size),'padding':self.padding,
            'receptor_sha256':self.receptor_sha256,'frame_id':self.frame_id,'frame_source':self.frame_source,
            'reference_sha256':self.reference_sha256,'reference_format':self.reference_format,
            'reference_frame_id':self.reference_frame_id,'reference_frame_source':self.reference_frame_source,
            'reference_coordinates':[list(x) for x in self.reference_coordinates],
            'reference_atom_count':len(self.reference_coordinates),
            'raw_size':list(self.raw_size) if self.raw_size is not None else None,'expanded_axes':list(self.expanded_axes)}
        return dict(payload,self_digest=digest(payload))

    @classmethod
    def from_dict(cls, payload):
        try:
            if type(payload) is not dict:
                raise ValueError('Site record must be a JSON object')
            value = dict(payload); signature = value.pop('self_digest')
            if signature != digest(value) or value.get('schema_id') not in ('aidd-site-definition-v1','aidd-site-definition-v2'):
                raise ValueError('site digest/schema mismatch')
            value['source'] = value.pop('site_source')
            count = value.pop('reference_atom_count')
            result = cls(**value)
            if type(count) is not int or count != len(result.reference_coordinates):
                raise ValueError('reference count mismatch')
            return result
        except PreparationError:
            raise
        except (TypeError,ValueError,KeyError) as exc:
            _refuse('SITE_INVALID', f'Invalid retained site record: {exc}')


def _reference_fields(data, format, frame_id, frame_source):
    if data is None:
        return {}
    return dict(reference_coordinates=reference_heavy_coordinates(data,format),
                reference_sha256=sha256_bytes(data),reference_format=format,
                reference_frame_id=frame_id,reference_frame_source=frame_source)


def site_from_explicit(center, size, *, receptor_sha256, frame_id, frame_source,
                       reference_data=None, reference_format='sdf', reference_frame_id=None,
                       reference_frame_source=None):
    return SiteDefinition('explicit',center,size,receptor_sha256,frame_id,frame_source,
        **_reference_fields(reference_data,reference_format,reference_frame_id,reference_frame_source))


def site_from_reference_ligand(reference_data, *, receptor_sha256, frame_id, frame_source,
                              reference_frame_id, reference_frame_source, padding=DEFAULT_PADDING,
                              reference_format='sdf'):
    fields = _reference_fields(reference_data,reference_format,reference_frame_id,reference_frame_source)
    coords = fields.get('reference_coordinates',())
    if not coords:
        _refuse('SITE_REQUIRED','Supply one reference ligand, never the whole protein')
    if type(padding) not in (int,float) or not math.isfinite(padding) or padding < MIN_REFERENCE_MARGIN:
        _refuse('SITE_INVALID','Reference padding must be finite and at least 2 A')
    center, raw, size = geometry_from_points(coords, padding=padding)
    return SiteDefinition('reference_ligand',center,size,
        receptor_sha256,frame_id,frame_source,padding=padding,raw_size=raw,
        expanded_axes=tuple(i for i,v in enumerate(raw) if size[i] > v),
        schema_id='aidd-site-definition-v2',**fields)


def geometry_from_points(coordinates, *, padding=DEFAULT_PADDING):
    """Shared heavy-point geometry for reference and observed-residue selectors."""
    coords = tuple(_triple(x) for x in coordinates)
    if not coords:
        _refuse('SITE_REQUIRED', 'Supply observed heavy-atom coordinates')
    if type(padding) not in (int,float) or not math.isfinite(padding) or padding < MIN_REFERENCE_MARGIN:
        _refuse('SITE_INVALID', 'Reference padding must be finite and at least 2 A')
    center = tuple(sum(x[i] for x in coords)/len(coords) for i in range(3))
    raw = tuple(max(x[i] for x in coords)-min(x[i] for x in coords)+2*padding for i in range(3))
    if any(v > MAX_EDGE for v in raw):
        _refuse('SITE_TOO_LARGE', 'An edge exceeds 30 A; never crop the site')
    return center, raw, tuple(round_vina_edge(max(MIN_COMPUTED_EDGE,v)) for v in raw)


def check_site(site=None, *, receptor_data=None, reference_data=None, center=None, size=None, legacy=False):
    """Check declared provenance and plausibility; geometry cannot prove frame identity."""
    if legacy:
        if center is None and size is None:
            _refuse('SITE_REQUIRED','Supply explicit center/box; no blind fallback')
        try:
            if center is None or size is None or len(center)!=3 or len(size)!=3:
                raise ValueError
            if any(not isinstance(x,str) or not math.isfinite(float(x)) for x in (*center,*size)) or any(float(x)<=0 for x in size):
                raise ValueError
        except (TypeError,ValueError,OverflowError):
            _refuse('BOX_INVALID','Legacy boxes require finite string triples and positive edges')
        return {'site_source':'legacy_explicit','checks':'numeric-only legacy compatibility; no new geometry/frame claim'}
    if site is None:
        _refuse('SITE_REQUIRED','Supply a site or legacy explicit center/box; no blind fallback')
    if type(site) is not SiteDefinition:
        _refuse('SITE_INVALID','Use SiteDefinition')
    # Reconstruct to reject even forced mutations of an otherwise frozen object.
    site = SiteDefinition.from_dict(site.to_dict())
    if reference_data is not None and not site.reference_coordinates:
        _refuse('SITE_INVALID','Reference data requires a bound reference; rebuild with '
                'site_from_explicit(reference_data=..., reference_frame_id=..., '
                'reference_frame_source=...) or site_from_reference_ligand')
    if not isinstance(receptor_data,bytes) or sha256_bytes(receptor_data) != site.receptor_sha256:
        _refuse('SITE_FRAME_MISMATCH','Site is not bound to these prepared receptor bytes')
    from .meeko_adapter import parse_pdbqt
    receptor = [a.xyz for a in parse_pdbqt(receptor_data.decode('ascii')).values() if a.element!='H']
    if not receptor:
        _refuse('SITE_NO_OVERLAP','Prepared receptor has no heavy atoms')
    margins = None; nearest = None
    if site.reference_coordinates:
        if (not isinstance(reference_data,bytes) or sha256_bytes(reference_data)!=site.reference_sha256 or
            reference_heavy_coordinates(reference_data,site.reference_format)!=site.reference_coordinates):
            _refuse('SITE_FRAME_MISMATCH','Reference bytes/coordinates do not match the bound site')
        nearest = min(math.dist(a,b) for a in site.reference_coordinates for b in receptor)
        if nearest >= MAX_REFERENCE_CONTACT:
            _refuse('SITE_FRAME_MISMATCH','No reference/receptor heavy-atom contact strictly below 6 A')
        margins = [min(x[i]-(site.center[i]-site.size[i]/2) for x in site.reference_coordinates) for i in range(3)]
        margins += [min((site.center[i]+site.size[i]/2)-x[i] for x in site.reference_coordinates) for i in range(3)]
        if min(margins) < MIN_REFERENCE_MARGIN-BOUNDARY_TOLERANCE:
            _refuse('SITE_COVERAGE','Box must cover every reference heavy atom with at least 2 A margin on every side')
    inside = sum(all(abs(x[i]-site.center[i])<=site.size[i]/2+BOUNDARY_TOLERANCE for i in range(3)) for x in receptor)
    if inside < MIN_RECEPTOR_ATOMS_INSIDE:
        _refuse('SITE_NO_OVERLAP','Box contains no receptor heavy atom; review the site')
    return {'receptor_heavy_atoms_inside':inside,'reference_min_contact_angstrom':nearest,
            'reference_face_margins_angstrom':margins,'boundary_tolerance_angstrom':BOUNDARY_TOLERANCE,
            'max_edge_angstrom':MAX_EDGE,'min_reference_margin_angstrom':MIN_REFERENCE_MARGIN,
            'reference_contact_cutoff_angstrom':MAX_REFERENCE_CONTACT,'contact_rule':'strictly_less_than',
            'frame_check':'declared provenance plus geometric plausibility; not proof of scientific frame identity',
            'minimum_receptor_atoms_inside':MIN_RECEPTOR_ATOMS_INSIDE}


@dataclass(frozen=True)
class SiteBackendJob(BackendJob):
    """BackendJob subtype; its original wire stays unchanged, with companion provenance."""
    _site_record_json: str = field(default='',repr=False,compare=False)

    @property
    def site_record(self):
        return json.loads(self._site_record_json)

    @classmethod
    def from_dict(cls, data):
        # The unchanged backend wire carries no companion. Recover the base
        # job only; use read_checked_site_handoff to recover checked provenance.
        return BackendJob.from_dict(data)
