"""Static release-skill/template checks; no product or scientific imports."""
import ast
from pathlib import Path
import json
import re
try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

ROOT = Path(__file__).parents[2]
SKILL = ROOT/'skills/aidock/SKILL.md'
EXAMPLES = ROOT/'examples/agent-handoff'


def test_portable_skill_discovery_frontmatter_and_links():
    skill=SKILL.read_text()
    assert skill.startswith('---\nname: aidock\ndescription: ')
    assert len(skill.split('---',2)[1].splitlines())==3
    description=skill.splitlines()[2].split('description: ',1)[1]
    assert isinstance(json.loads(description),str)
    assert 'skills/aidock/SKILL.md' in (ROOT/'README.md').read_text()
    assert 'pip does not automatically install or register this Agent skill' in skill.replace('**','')
    for forbidden in ('/Users/','/workspace/','paseo.json scripts','tools/activate_docking_env.sh','.agents/skills/'):
        assert forbidden not in skill
    for target in re.findall(r'\]\(([^)]+)\)',skill):
        if target.startswith('https://'):continue
        assert not Path(target).is_absolute()
        assert (SKILL.parent/target).resolve().is_relative_to(ROOT)
        assert (SKILL.parent/target).is_file()


def test_navigation_is_not_a_parallel_operator_workflow():
    navigation=(ROOT/'docs/AGENT_PREPARATION_GUIDE.md').read_text()
    assert '../skills/aidock/SKILL.md' in navigation
    assert len(navigation)<1200
    assert '```' not in navigation
    assert '## 1.' not in navigation


def test_blank_config_is_syntax_only_and_never_an_execution_answer():
    config=tomllib.loads((EXAMPLES/'reviewed-v2.blank.toml').read_text())
    assert config['schema']=='aidd-single-entry-v2'
    assert config['authorization']=={'allow_execute':False}
    assert config['site']['confirmed'] is False
    assert config['ligand']['state']['confirmed'] is False
    assert config['receptor']['state']['ionization_confirmed'] is False
    assert config['complex']['model']=='REQUIRED_POSITIVE_INTEGER'
    assert config['complex']['dry_receptor']=='REQUIRED_REVIEWED_BOOLEAN'
    assert not config['receptor']['sha256'] and not config['ligand']['sha256']
    assert config['complex']['exclude_residues']==[]
    assert config['repair']['altloc_choices']=={}
    assert config['receptor']['state']['template_policy']['overrides']=={}
    assert 'occupancy_profile' not in config['repair']
    assert config['vina']=={'seed':20260806,'seed_source':'docs/HANDOFF.md:RIGID-2 seed provenance (2026-08-06)',
        'seed_policy':'frozen','exhaustiveness':16,'num_modes':20,'cpu':1,'energy_range':3}


def test_blank_worksheet_keeps_unknowns_and_has_no_case_answers():
    raw=(EXAMPLES/'decision-worksheet.blank.json').read_text();worksheet=json.loads(raw)
    assert worksheet['status']=='UNRESOLVED_NOT_EXECUTABLE'
    assert worksheet['inputs'][0]['sha256'] is None
    assert worksheet['inputs'][0]['size_bytes'] is None
    assert worksheet['inputs'][0]['path'] is None
    row=worksheet['decisions'][0]
    assert row['choice'] is None and row['decision_status']=='UNRESOLVED'
    assert row['config_field'] is None and row['target_id'] is None
    assert row['observed_evidence'] is None and row['rationale'] is None
    assert row['uncertainty'] is None and row['alternatives']==[]
    assert worksheet['protocol']['owner_scope_ref'] is None
    assert 'not a runtime schema/config/permission token' in worksheet['document_role']
    assert worksheet['protocol']['authorized_stages'] is None and worksheet['protocol']['budgets'] is None
    assert worksheet['preflight_ref']['path'] is None and worksheet['preflight_ref']['sha256'] is None
    assert worksheet['authorized_config_ref'] is None and worksheet['authorized_diff'] is None
    for forbidden in ('BRD4','3P5O','EAM','P38','GLN59','HIS77','"HIE"','"A:'):
        assert forbidden not in raw
    assert 'own hash inside itself' in raw


def test_sdist_has_the_canonical_skill_and_templates():
    manifest=(ROOT/'MANIFEST.in').read_text().splitlines()
    assert 'include skills/aidock/SKILL.md' in manifest
    assert 'include examples/agent-handoff/decision-worksheet.blank.json' in manifest
    assert 'include examples/agent-handoff/BRD4_PUBLIC_INPUTS.md' in manifest
    assert 'recursive-include examples *.toml' in manifest
    assert SKILL.is_file() and (EXAMPLES/'reviewed-v2.blank.toml').is_file()
    # No registration hook is introduced into the Python distribution.
    project=tomllib.loads((ROOT/'pyproject.toml').read_text())
    assert project['project']['scripts']=={'aidd-docking':'aidd_docking.entry.cli:main'}


def test_public_recipe_distinguishes_roles_and_retained_only_regression():
    data=(EXAMPLES/'BRD4_PUBLIC_INPUTS.md').read_text()
    assert 'https://files.rcsb.org/download/3P5O.pdb' in data
    assert 'https://files.rcsb.org/ligands/download/EAM_ideal.sdf' in data
    assert 'bdb7896d73822aba8aaeceec90f2834e6f368f43c0f658556392586393d0996a' in data
    assert '069be82d4f51515b7e940546d363d4d833db4be2ce3ffcafb9c95229634fd9f9' in data
    assert '**whole-file hashes differed**' in data
    assert '**P38 is retained-only same-version regression.**' in data
    assert 'no\nreceptor exclusions, altloc choices, repair approvals or state answer key' in data


def test_skill_examples_use_existing_cli_options_and_parse_as_python():
    skill=SKILL.read_text()
    for block in re.findall(r'```python\n(.*?)```',skill,re.S):ast.parse(block)
    entry=ast.parse((ROOT/'src/aidd_docking/entry/cli.py').read_text())
    figure=ast.parse((ROOT/'src/aidd_docking/presentation/figure.py').read_text())
    options={node.args[0].value for tree in (entry,figure) for node in ast.walk(tree)
             if isinstance(node,ast.Call) and isinstance(node.func,ast.Attribute) and node.func.attr=='add_argument'
             and node.args and isinstance(node.args[0],ast.Constant) and isinstance(node.args[0].value,str)}
    referenced=set(re.findall(r'(?<![A-Za-z0-9_])--[a-z][a-z-]*',skill))
    assert referenced<=options
    assert 'mode="execute", NOT mode="run"' in skill
    assert 'mode="inputs"' in skill and 'mode="plan"' in skill
    assert 'No score, future pose' in skill
    assert 'No default HIS tautomer' in skill
    configs=set(re.findall(r'--config "\$CASE/([^\"]+)"',skill))
    assert configs=={'reviewed.no-execute.toml','authorized.toml'}
    assert 'Check scope once up front' in skill
    assert 'Inputs-only scope' in skill and 'Full-case scope' in skill
    for obsolete in ('inputs-authorized.toml','native-authorized.toml','Never pass that derivative to `run`','Plan the derivative read-only'):
        assert obsolete not in skill
    assert '/axes/ligand/evidence/stereo' in skill
    assert '"atom:<i>"' in skill and '"bond:<i>-<j>"' in skill
    assert 'deterministic convention ONLY after' in skill
    assert 'local context/contact/clash' in skill and 'complete-backbone' in skill
    assert 'NATIVE_RUN="$CASE/staging/native-001"' in skill
    assert 'unset PYTHONHOME PYTHONPATH' in skill
    assert 'receptor_source.pdb' in skill and 'PRESENT_RECEPTOR' in skill
