"""CSV field contract and editable prompt profiles."""
from __future__ import annotations
from copy import deepcopy
from pathlib import Path
import yaml
import re

COLUMNS = 'DATAID SMILES Name IUPAC StdInChl StdInChIKey Pharmacophore Core ResearchStage TherapeuticUsage logP_exp logD_exp logS_exp KineticSolubility ThermodynamicSolubility RecruitingProtein_Affinity IsActive ModeOfAction PrimaryTarget PrimaryTargetDegInfo DegronType SecondaryTarget SecondaryTargetDegInfo RecruitingProtein RecruitingProtein_UniProtID AntiCellProliferation TernaryEC50 PK ADMET_profile SafetyPharmacology InVivoPD SourceAddress_Website PDB glueCodeInPDB CryoEM Formula MolWeight ExactMass clogP logS tPSA HBACount HBDCount RotatableBondCount Rings AliphaticRings AromaticRings AliphaticHeteroRings AromaticHeteroRings HeavyAtoms HeteroAtoms SpiroAtoms BridgeheadAtoms'.split()
GENERATED = set('DATAID SMILES Name IUPAC StdInChl StdInChIKey SourceAddress_Website Formula MolWeight ExactMass clogP logS tPSA HBACount HBDCount RotatableBondCount Rings AliphaticRings AromaticRings AliphaticHeteroRings AromaticHeteroRings HeavyAtoms HeteroAtoms SpiroAtoms BridgeheadAtoms'.split())
DEFAULT_PROFILE = Path(__file__).resolve().parents[1] / 'profiles' / 'molgluedb.yaml'
STRUCTURE_FIELDS = {'Pharmacophore', 'Core'}
DEFERRED_FIELDS = {'ResearchStage', 'TherapeuticUsage'}
GENERATED |= STRUCTURE_FIELDS


def validate_profile(profile, allow_empty=False):
    p = deepcopy(profile)
    if not isinstance(p, dict) or not isinstance(p.get('fields'), dict):
        raise ValueError('The configuration must contain a fields object')
    # Migrate historical task/UI profiles. These fields cannot be re-enabled via old JSON.
    for key in STRUCTURE_FIELDS | DEFERRED_FIELDS:
        p['fields'].pop(key, None)
    for key, cfg in p['fields'].items():
        if not isinstance(key, str) or not re.fullmatch(r'[A-Za-z\u4e00-\u9fff][A-Za-z0-9_\u4e00-\u9fff]{0,79}', key) or key in GENERATED or key in {'RecordID', 'DocumentID', 'ReviewRequired', 'ReviewFlags', 'CanonicalSMILES', 'GlueRoute'}:
            raise ValueError(f'Unknown or automatically generated field: {key}')
        if not isinstance(cfg, dict) or not isinstance(cfg.get('enabled', True), bool):
            raise ValueError(f'{key}: enabled must be a boolean')
        if not isinstance(cfg.get('instruction'), str) or not cfg['instruction'].strip():
            raise ValueError(f'{key}: Enter an extraction prompt')
    if not allow_empty and not any(c.get('enabled', True) for c in p['fields'].values()):
        raise ValueError('Enable at least one field')
    p.setdefault('profile_id', 'molgluedb_degrader')
    p.setdefault('scope', '提取原创分子胶降解剂研究中的化合物及对照；未证实为分子胶的对照不得标记为已证实分子胶。')
    p.setdefault('identity_instruction', '提取明确的文献内化合物编号、名称、IUPAC与原文SMILES；不得凭空生成SMILES。')
    p.setdefault('chunk_chars', 14000)
    for key in ('profile_id', 'scope', 'identity_instruction'):
        if not isinstance(p[key], str) or not p[key].strip():
            raise ValueError(f'{key} must be non-empty text')
    if not isinstance(p['chunk_chars'], int) or not 2000 <= p['chunk_chars'] <= 40000:
        raise ValueError('chunk_chars must be an integer from 2000 to 40000')
    return p


def load_profile(path=None):
    return validate_profile(yaml.safe_load(Path(path or DEFAULT_PROFILE).read_text(encoding='utf-8')))
