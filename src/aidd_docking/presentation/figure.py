"""Export one retained pose. Run with python -m aidd_docking.presentation.figure."""
import argparse
import json
from pathlib import Path

from . import _pymol_layout as layout
from ._pymol_inputs import build_packet
from ._pymol_worker import (binding_checks, direct_residue_texts, footprint_residue_plan,
                            validate_object, view_equal)


def labels(packet, plan):
    names = direct_residue_texts(packet)
    placed = [item for item in plan['items']['tags'] if
              plan['placement_audit']['tags'].get(item['annotation_id'], {}).get('status') == 'PLACED']
    shown = {item['source_link']['residue_key'] for item in placed}
    return placed, [name for key, name in names.items() if key not in shown]


def export(bundle, rank, out):
    p = build_packet(bundle, {'rank': rank})
    p['rules'] = layout.RULES
    p['layout'] = layout.choose(p)
    plan = footprint_residue_plan(p, vars(layout))
    placed, omitted = labels(p, plan)
    from PIL import Image, ImageDraw
    import pymol2
    out.mkdir(exist_ok=False)
    w, h = (layout.RULES[k] for k in ('width', 'height'))
    views = {'Overview': p['layout']['overview'], 'Pocket': p['layout']['selected']['view']}
    binding_checks(p)
    with pymol2.PyMOL() as pm:
        c = pm.cmd
        c.viewport(w, h)
        for key in ('retain_order', 'pdb_retain_ids', 'orthoscopic', 'ray_opaque_background'):
            c.set(key, 1)
        c.load(p['receptor_path'], 'rec'); c.load(p['ligand_path'], 'lig')
        c.unbond('rec', 'rec')
        for e in p['receptor_edges']:
            c.bond('rec and id %d' % e['a'], 'rec and id %d' % e['b'], order=4 if e['order']==1.5 else int(e['order']))
        c.hide('everything'); c.bg_color('white'); c.set_color('protein_teal', [.40,.68,.79])
        for i, fragment in enumerate(p['fragments']):
            c.select_list('fragment_atoms', 'rec', [n for k in fragment for n in p['residues'][k]['serials']], mode='id')
            obj = 'cartoon_%d' % i
            c.create(obj, 'fragment_atoms'); c.dss(obj); c.show('cartoon', obj); c.color('protein_teal', obj)
            pocket = 'pocket_' + obj
            c.create(pocket, obj); c.show('cartoon', pocket); c.color('protein_teal', pocket)
            c.set('cartoon_transparency', .68, pocket); c.disable(pocket)
        c.show('surface', 'rec'); c.set('surface_color','protein_teal','rec'); c.set('transparency', .91,'rec')
        c.show('sticks','lig'); c.color('orange','lig and elem C'); c.color('gray65','rec and elem C')
        for scene, view in views.items():
            if scene == 'Pocket':
                c.disable('cartoon_*'); c.enable('pocket_cartoon_*')
                if p['key_serials']:
                    c.select_list('event_atoms','rec',p['key_serials'],mode='id'); c.show('sticks','event_atoms')
                for item in placed:
                    c.pseudoatom('tags', pos=item['xyz'], label=item['text'])
                if placed:
                    c.hide('everything','tags'); c.show('labels','tags'); c.set('label_font_id',7,'tags'); c.set('label_color','black','tags'); c.set('label_bg_color','white','tags'); c.set('label_bg_transparency',.22,'tags')
            c.set_view(view); c.scene(scene,'store')
        c.save(str(out/'scene.pse'))
    with pymol2.PyMOL() as pm:
        c = pm.cmd; c.viewport(w,h); c.load(str(out/'scene.pse'))
        for scene, view in views.items():
            c.scene(scene,'recall',animate=0)
            if not view_equal(c.get_view(), view): raise ValueError('Reopened camera mismatch')
            validate_object(c,'lig',p['pose']['atoms'],p['ligand_mol_edges'],p,ligand=True)
            validate_object(c,'rec',p['atoms'],p['receptor_edges'],p)
            c.png(str(out/(scene+'.png')), width=w,height=h,ray=1); c.sync()
    binding_checks(p)
    xy = [layout.project(a['xyz'], views['Overview']) for a in p['pose']['atoms']]
    with Image.open(out/'Overview.png') as a, Image.open(out/'Pocket.png') as b:
        overview = a.convert('RGB'); draw = ImageDraw.Draw(overview)
        box = (min(v[0] for v in xy)-12,min(v[1] for v in xy)-12,max(v[0] for v in xy)+12,max(v[1] for v in xy)+12)
        for deg in range(0,360,24):
            draw.arc(box,deg,deg+15,fill='white',width=9); draw.arc(box,deg,deg+15,fill='black',width=4)
        canvas = Image.new('RGB',(w+w//2,h),'white'); canvas.paste(overview.resize((w//2,h//2)),(0,h//4)); canvas.paste(b,(w//2,0)); canvas.save(out/'composed.png')
    pose = p['pose']; caption = f"{p['case_id']} | {pose['id']} | rank {rank} | Vina {pose['score']} kcal/mol\n左：全蛋白；右：口袋。棒状残基来自本姿势已记录的相互作用，不代表能量贡献。\n未内联标注：{', '.join(omitted) or '无'}。不代表实验证实的结合模式。\n"
    if p.get('receptor_projection'):
        caption = caption.replace('左：全蛋白', '左：评分受体') + p['receptor_projection']['note'] + '\n'
    (out/'caption.txt').write_text(caption,encoding='utf-8')
    (out/'figure.json').write_text(json.dumps(dict(pose_id=pose['id'],rank=rank,score=pose['score'],source_result_digest=p['source_result_digest'],shown=[i['text'] for i in placed],omitted=omitted,qc=p['qc'],warnings=p['warnings']),ensure_ascii=False,indent=2))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--presentation',required=True,type=Path); cli.add_argument('--rank',required=True,type=int); cli.add_argument('--output',required=True,type=Path)
    args = cli.parse_args(); export(args.presentation,args.rank,args.output.absolute())


if __name__ == '__main__':
    main()
