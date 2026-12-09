from medchem_scout.agents.verification_agent import VerificationAgent
from medchem_scout.core.schemas import DocumentBlock


def test_bind_compound_ids_with_text_smiles():
    agent = VerificationAgent()
    blocks = [
        DocumentBlock(
            page_index=1,
            block_type="paragraph",
            text="Compound 1 was prepared. SMILES: CC(=O)Oc1ccccc1C(=O)O.",
            source_backend="test",
        ),
        DocumentBlock(
            page_index=1,
            block_type="paragraph",
            text="JX-205 showed good properties.",
            source_backend="test",
        ),
    ]

    result = agent.run(blocks=blocks, parser_backend="paddleocr_vl")
    compounds = result["compounds"]

    ids = [c.compound_id for c in compounds]
    assert "Compound-1" in ids or "JX-205" in ids
    assert any(c.smiles for c in compounds)


def test_generate_unnamed_when_only_smiles_found():
    agent = VerificationAgent()
    blocks = [
        DocumentBlock(
            page_index=1,
            block_type="paragraph",
            text="SMILES: CCOC(=O)N1CCN(CC1)C2=NC=CC=N2",
            source_backend="test",
        )
    ]

    result = agent.run(blocks=blocks, parser_backend="paddleocr_vl")
    compounds = result["compounds"]

    assert compounds
    assert compounds[0].compound_id.startswith("UNNAMED-")
    assert compounds[0].smiles
