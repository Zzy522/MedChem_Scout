from medchem_scout.agents.activity_extractor_agent import ActivityExtractorAgent
from medchem_scout.core.schemas import ActivityRecord, DocumentBlock
from types import SimpleNamespace


def test_parse_columns_rows_payload_and_dedupe():
    agent = object.__new__(ActivityExtractorAgent)
    block = DocumentBlock(page_index=3, text="Table 1")

    payload = {
        "columns": [
            "compound_id",
            "compound_name",
            "target",
            "metric_name",
            "value",
            "unit",
            "context",
            "page_index",
        ],
        "rows": [
            ["C1", "Cmpd-1", "BTK", "IC50", "12.3", "nM", "Enzyme assay", 5],
            ["C1", "Cmpd-1", "BTK", "IC50", "12.3", "nM", "Enzyme assay", 5],
        ],
    }

    rows = agent._parse_llm_response(payload, block)

    assert len(rows) == 1
    assert rows[0].compound_id == "C1"
    assert rows[0].compound_name == "Cmpd-1"
    assert rows[0].target == "BTK"
    assert rows[0].metric_name == "IC50"
    assert rows[0].value == 12.3
    assert rows[0].unit == "nM"
    assert rows[0].context == "Enzyme assay"
    assert rows[0].page_index == 5


def test_parse_legacy_payload_is_backward_compatible():
    agent = object.__new__(ActivityExtractorAgent)
    block = DocumentBlock(page_index=7, text="Results")

    payload = {
        "activities": [
            {
                "header": "IC50",
                "compound_id": "A1",
                "compound_name": "A-1",
                "target": "CDK2",
                "value": "88",
                "unit": "nM",
                "context": "Cell assay",
                "metric_name": "IC50",
                "original_sentence": "A1 showed IC50 88 nM",
            }
        ],
        "custom_entries": [
            {
                "compound_id": "A1",
                "compound_name": "A-1",
                "target": "CDK2",
                "metric_name": "Dmax",
                "original_sentence": "A1 showed Dmax 90%",
                "extracted_value": "90",
                "notes": "legacy",
            }
        ],
    }

    rows = agent._parse_llm_response(payload, block)

    assert len(rows) == 2
    assert rows[0].compound_id == "A1"
    assert rows[0].page_index == 7
    assert rows[1].metric_name == "Dmax"


def test_select_candidates_score_positive_mode():
    agent = object.__new__(ActivityExtractorAgent)
    agent.settings = SimpleNamespace(
        activity_candidate_mode="score_positive",
        activity_candidate_min_score=2,
        activity_candidate_max_blocks=2,
        activity_candidate_top_k=99,
    )

    candidates = [
        (5, DocumentBlock(page_index=1, text="A")),
        (2, DocumentBlock(page_index=1, text="B")),
        (1, DocumentBlock(page_index=1, text="C")),
    ]

    mode, min_score, max_blocks, selected = agent._select_candidates(candidates)

    assert mode == "score_positive"
    assert min_score == 2
    assert max_blocks == 2
    assert [score for score, _ in selected] == [5, 2]


def test_select_candidates_score_positive_sends_all_scored_blocks():
    agent = object.__new__(ActivityExtractorAgent)
    agent.settings = SimpleNamespace(
        activity_candidate_mode="score_positive",
        activity_candidate_min_score=2,
        activity_candidate_max_blocks=1,
        activity_candidate_top_k=99,
    )

    candidates = [
        (5, DocumentBlock(page_index=1, text="A")),
        (2, DocumentBlock(page_index=2, text="B")),
        (1, DocumentBlock(page_index=3, text="C")),
    ]

    mode, min_score, max_blocks, selected = agent._select_candidates(candidates)

    assert mode == "score_positive"
    assert min_score == 2
    assert max_blocks == 1
    assert [score for score, _ in selected] == [5, 2]


def test_noise_and_footer_are_filtered_before_scoring():
    agent = object.__new__(ActivityExtractorAgent)

    noise_block = DocumentBlock(page_index=1, block_type="paragraph", text="6. REFERENCES")
    footer_block = DocumentBlock(page_index=1, block_type="page_footer", text="IC50 = 12 nM")

    noise_score = agent._candidate_score(noise_block, article_type="unknown", route_decision={})
    footer_score = agent._candidate_score(footer_block, article_type="unknown", route_decision={})

    assert noise_score == 0
    assert footer_score == 0


def test_table_block_is_split_by_rows():
    agent = object.__new__(ActivityExtractorAgent)

    table_text = (
        "Table 3\n"
        "<table>"
        "<tr><td>Compound</td><td>IC50</td></tr>"
        "<tr><td>A</td><td>1.0</td></tr>"
        "<tr><td>B</td><td>2.0</td></tr>"
        "<tr><td>C</td><td>3.0</td></tr>"
        "<tr><td>D</td><td>4.0</td></tr>"
        "<tr><td>E</td><td>5.0</td></tr>"
        "</table>"
    )
    block = DocumentBlock(page_index=8, block_type="table", text=table_text)

    from types import SimpleNamespace    agent.settings = SimpleNamespace(activity_table_preprocess_csv=True)    chunks, metadata = agent._prepare_table_chunks(block=block, max_chars=8000, table_chunk_rows=2)    assert [c['row_indices'] for c in chunks] == [[1, 2], [3, 4], [5]]    assert metadata['expected_rows'] == 5    assert all('Compound' in c['text'] and 'IC50' in c['text'] for c in chunks)

    assert len(chunks) == 3


def test_dedupe_prefers_uncertainty_rich_record():
    agent = object.__new__(ActivityExtractorAgent)

    plain = ActivityRecord(
        header="DC50",
        compound_id="A",
        compound_name="Cmpd-A",
        target="IKZF1",
        metric_name="dc50",
        value=15.64,
        unit="nM",
        extracted_value="15.64",
        original_sentence="DC50 was 15.64 nM.",
    )
    rich = ActivityRecord(
        header="DC50",
        compound_id="A",
        compound_name="Cmpd-A",
        target="IKZF1",
        metric_name="dc50",
        value=15.64,
        unit="nM",
        extracted_value="15.64±1.8",
        original_sentence="DC50=15.64±1.8 nM, Dmax=78.3±9.1%.",
    )

    rows = agent._dedupe_records([plain, rich])

    assert len(rows) == 1
    assert rows[0].extracted_value == "15.64±1.8"


def test_to_float_parses_value_with_uncertainty_marker():
    agent = object.__new__(ActivityExtractorAgent)

    value = agent._to_float("15.64±1.8")

    assert value == 15.64
