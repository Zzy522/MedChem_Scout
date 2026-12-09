from medchem_scout.agents.iupac_extractor_agent import IUPACExtractorAgent

from medchem_scout.core.schemas import DocumentBlock





def test_normalize_extracted_identity_preserves_id_name_and_iupac():
    agent=object.__new__(IUPACExtractorAgent)
    name="N-(4-(3-(benzylamino)imidazo[1,2-a]pyridin-2-yl)phenyl)-2-chloroacetamide"
    row={'compound_id':'(1)','compound_name':'1076388','iupac_name':name}
    parsed=agent._normalize_record(row,{'text':name+' (1) 1076388','page_index':1,'source_block_ids':['b1']})
    assert parsed['compound_id']=='(1)' and parsed['compound_name']=='1076388'
    assert parsed['iupac_name']==name





def test_normalize_adduct_from_mz_name():

    agent = object.__new__(IUPACExtractorAgent)



    adduct = agent._normalize_adduct(adduct="", mz_name="[M+H]+")

    assert adduct == "H"



    adduct2 = agent._normalize_adduct(adduct="", mz_name="[M+Na]+")

    assert adduct2 == "Na"



    adduct3 = agent._normalize_adduct(adduct="", mz_name="[M+K]+")

    assert adduct3 == "K"



    adduct4 = agent._normalize_adduct(adduct="", mz_name="[M+HCOO]-")

    assert adduct4 == "HCOO"



    adduct5 = agent._normalize_adduct(adduct="", mz_name="[2M+H]+")

    assert adduct5 == "2M+H"





def test_formula_sanitize_for_latex_style_formula():

    agent = object.__new__(IUPACExtractorAgent)

    raw = "C $ _{22} $H $ _{19} $ClN $ _{4} $O"



    out = agent._sanitize_formula(raw)



    assert out == "C22H19ClN4O"





def test_alias_fallback_compound_name_disabled():

    agent = object.__new__(IUPACExtractorAgent)

    txt = "((...))phosphonicAcid(SD-433). This compound was synthesized..."



    name = agent._fallback_compound_name(txt)



    assert name == ""





def test_page_route_preserves_characterization_and_excludes_references_upstream():
    from medchem_scout.pipelines.full_from_parse import filter_universal_noise
    agent=object.__new__(IUPACExtractorAgent)
    blocks=[DocumentBlock(page_index=10,block_type='title',text='EXPERIMENTAL SECTION'),
        DocumentBlock(page_index=10,text='Compound 118. 1H NMR (400 MHz) and HRMS m/z calculated for C22H19ClN4O.'),
        DocumentBlock(page_index=10,block_type='title',text='REFERENCES'),
        DocumentBlock(page_index=10,text='Cited background compound')]
    sections,_=agent._collect_sections_with_diagnostics(filter_universal_noise(blocks))
    assert len(sections)==1 and sections[0]['section_type']=='page_corpus'
    assert '1H NMR' in sections[0]['text'] and 'Cited background' not in sections[0]['text']





def test_header_noise_is_not_sent_even_with_mass_hint():
    agent=object.__new__(IUPACExtractorAgent)
    blocks=[DocumentBlock(page_index=1,block_type='page_header',text='Noisy HRMS m/z header'),
            DocumentBlock(page_index=1,text='Compound 1 ethanol, HRMS m/z 47.')]
    sections,_=agent._collect_sections_with_diagnostics(blocks)
    assert 'Noisy HRMS' not in sections[0]['text'] and 'Compound 1' in sections[0]['text']





def test_page_route_keeps_long_iupac_names_unchanged():
    agent=object.__new__(IUPACExtractorAgent)
    text="N-(4-(3-(benzylamino)imidazo[1,2-a]pyridin-2-yl)phenyl)-2-chloroacetamide"
    sections,_=agent._collect_sections_with_diagnostics([DocumentBlock(page_index=2,text=text)])
    assert text in sections[0]['text']





def test_collect_sections_uses_full_page_sections_and_keeps_next_page_prefix():

    agent = object.__new__(IUPACExtractorAgent)

    blocks = [

        DocumentBlock(

            page_index=12,

            block_type="paragraph",

            text=(

                "text N-(4-(3-(benzylamino)imidazo[1,2-a]pyridin-2-yl)phenyl)-2-chloroacetamide "

                "(118). 1H NMR (400 MHz, DMSO-d6) ..."

            ),

        ),

        DocumentBlock(

            page_index=12,

            block_type="paragraph",

            text="text Additional characterization details and yield 65%.",

        ),

        DocumentBlock(

            page_index=13,

            block_type="paragraph",

            text="text Continuation: 13C NMR (126 MHz, DMSO-d6) and HRMS (ESI) m/z calcd 456.12.",

        ),

    ]



    sections, diag = agent._collect_sections_with_diagnostics(blocks)



    assert len(sections) == 2

    assert [int(s.get("page_index", 0) or 0) for s in sections] == [12, 13]

    assert all(s.get("section_type") == "page_corpus" for s in sections)

    assert int(diag.get("page_plus_one_added", 0) or 0) == 0

    assert int(diag.get("candidate_counts", {}).get("page_corpus", 0) or 0) == 2

    assert "Continuation" in sections[0]["text"]





def test_clean_page_artifacts_removes_doi_and_footer_lines():

    from medchem_scout.clients.pymupdf_client import _strip_page_artifacts



    raw = "Journal of Medicinal Chemistry\nhttps://doi.org/10.1021/abc\nCompound 1\n2738\npubs.acs.org/jmc\n"



    cleaned = _strip_page_artifacts(raw)



    assert "https://doi.org" not in cleaned

    assert "Journal of Medicinal Chemistry" not in cleaned

    assert "pubs.acs.org/jmc" not in cleaned

    assert "Compound 1" in cleaned





def test_normalize_record_keeps_empty_iupac_without_meta_fallback():

    agent = object.__new__(IUPACExtractorAgent)

    row = {

        "compound_id": "NA",

        "compound_name": "",

        "iupac_name": "",

        "formula": "",

        "mz_name": "[M+H]+",

        "mz": 391.24,

        "adduct": "",

    }

    section = {

        "page_index": 8,

        "heading": "N-(4-(3-(benzylamino)imidazo[1,2-a]pyridin-2-yl)phenyl)-2-chloroacetamide",

        "text": "LCMS (ESI): m/z calcd 391.24",

        "section_type": "page_corpus",

        "source_block_type": "paragraph",

        "source_block_ids": ["b1"],

        "meta": {

            "compound_id": "NA",

            "compound_name": "",

            "iupac_name": "N-(4-(3-(benzylamino)imidazo[1,2-a]pyridin-2-yl)phenyl)-2-chloroacetamide",

        },

    }



    normalized = agent._normalize_record(row=row, section=section)



    assert normalized["iupac_name"] == ""





def test_ncb_route_excludes_methods_and_keeps_later_experimental_content():
    from medchem_scout.pipelines.full_from_parse import filter_ncb_sections
    blocks=[DocumentBlock(page_index=1,block_type='title',text='METHODS'),
        DocumentBlock(page_index=1,text='Method metadata'),
        DocumentBlock(page_index=2,block_type='title',text='Experimental results'),
        DocumentBlock(page_index=2,text='Compound 1 characterization')]
    kept=filter_ncb_sections(blocks)
    assert any('Compound 1' in b.text for b in kept)
    assert not any('Method metadata' in b.text for b in kept)
