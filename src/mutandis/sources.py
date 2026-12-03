"""The source registry: what each resource is, and on what terms.

Licence terms are held here in machine-readable form so that the code can enforce
them instead of relying on the person running it having read NOTICE.md. Two rules
are enforced:

1. A source marked ``restricted`` is never contacted unless its flag is set. The
   terms are printed the first time it is enabled in a session.
2. Nothing is cached to disk from a source whose terms do not permit retaining a
   copy, except the short-lived request cache, which is cleared with
   ``mutandis --clear-cache``.

Terms were read from the live pages on 2 December 2026. They change. ``verified``
records when, so a stale entry is visible rather than silently trusted.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass

__all__ = ["Source", "SOURCES", "default_sources", "restricted_sources", "citation_for"]


@dataclass(frozen=True, slots=True)
class Source:
    key: str
    name: str
    licence: str
    url: str
    #: False when the terms permit any use, including commercial. True when the
    #: source is free only for non-commercial or academic use, which makes it
    #: opt-in.
    restricted: bool
    #: Whether the terms permit redistributing the data inside this repository.
    #: True for ELM alone among the restricted sources.
    redistributable: bool
    citation: str
    verified: str = "2026-12-02"
    note: str = ""


SOURCES: dict[str, Source] = {
    "uniprot": Source(
        key="uniprot",
        name="UniProtKB",
        licence="CC BY 4.0",
        url="https://www.uniprot.org/help/license",
        restricted=False,
        redistributable=True,
        citation=(
            "The UniProt Consortium. UniProt: the Universal Protein Knowledgebase "
            "in 2025. Nucleic Acids Res. doi:10.1093/nar/gkae1010"
        ),
    ),
    "mobidb": Source(
        key="mobidb",
        name="MobiDB",
        licence="CC BY 4.0",
        url="https://mobidb.org/about#license",
        restricted=False,
        redistributable=True,
        citation=(
            "Piovesan D et al. MobiDB in 2025: Integrating ensemble properties and "
            "function annotations for intrinsically disordered proteins. Nucleic "
            "Acids Res. doi:10.1093/nar/gkae969"
        ),
        verified="2026-12-03",
        note=(
            "Merges curated regions from DisProt (CC BY 4.0), ELM (non-commercial), "
            "DIBS, IDEAL, MFIB, LMPID and MoMAP. This tool keeps the curating "
            "resource beside each region rather than using MobiDB's merged roll-up, "
            "so a commercial user can see when a claim rests on ELM."
        ),
    ),
    "alphafold": Source(
        key="alphafold",
        name="AlphaFold Protein Structure Database",
        licence="CC BY 4.0",
        url="https://alphafold.ebi.ac.uk/faq",
        restricted=False,
        redistributable=True,
        citation=(
            "Varadi M et al. AlphaFold Protein Structure Database in 2024. "
            "Nucleic Acids Res. doi:10.1093/nar/gkad1011"
        ),
        note="Coordinates are a prediction. pLDDT below 70 means the local geometry is unreliable.",
    ),
    "protvar": Source(
        key="protvar",
        name="ProtVar",
        licence="CC BY 4.0",
        url="https://www.ebi.ac.uk/ProtVar/about",
        restricted=False,
        redistributable=True,
        citation=(
            "Stephenson JD et al. ProtVar: mapping and contextualizing human "
            "missense variation. Nucleic Acids Res 2024;52:W140-W147. "
            "doi:10.1093/nar/gkae413"
        ),
        verified="2026-12-03",
        note=(
            "An EMBL-EBI service that serves other people's predictions. Its score "
            "endpoint returns AlphaMissense, EVE, ESM1b and popEVE; this tool asks "
            "for AlphaMissense alone, because the others do not all state terms it "
            "could pass on to the person running it."
        ),
    ),
    "foldx": Source(
        key="foldx",
        name="FoldX (via ProtVar's precomputation)",
        licence="CC BY 4.0 for the values, as ProtVar's own data",
        url="https://www.ebi.ac.uk/ProtVar/about",
        restricted=False,
        redistributable=True,
        citation=(
            "Guerois R, Nielsen JE, Serrano L. Predicting changes in the stability "
            "of proteins and protein complexes: a study of more than 1000 "
            "mutations. J Mol Biol 2002;320:369-387. "
            "doi:10.1016/S0022-2836(02)00442-4"
        ),
        verified="2026-12-03",
        note=(
            "FoldX itself is licensed software and this tool does not run it. "
            "EMBL-EBI ran FoldX v5.0 BuildModel over the human AlphaFold models "
            "and publishes the results through ProtVar, so what is retrieved here "
            "is ProtVar's data under ProtVar's terms. The force field's published "
            "standard deviation, 0.81 kcal/mol over 1030 mutants, is the threshold "
            "the report applies to it."
        ),
    ),
    "alphamissense": Source(
        key="alphamissense",
        name="AlphaMissense",
        licence="CC BY 4.0",
        url="https://github.com/google-deepmind/alphamissense#license-and-disclaimer",
        restricted=False,
        redistributable=True,
        citation=(
            "Cheng J et al. Accurate proteome-wide missense variant effect "
            "prediction with AlphaMissense. Science 2023. "
            "doi:10.1126/science.adg7492"
        ),
        verified="2026-12-03",
        note=(
            "DeepMind's own terms: the predictions carry varying confidence, and "
            "AlphaMissense has not been validated for, and is not approved for, any "
            "clinical use. Reached through ProtVar, not downloaded in bulk."
        ),
    ),
    "pdb": Source(
        key="pdb",
        name="RCSB Protein Data Bank",
        licence="CC0 1.0",
        url="https://www.rcsb.org/pages/usage-policy",
        restricted=False,
        redistributable=True,
        citation="Berman HM et al. The Protein Data Bank. Nucleic Acids Res 2000;28:235-242",
    ),
    "intact": Source(
        key="intact",
        name="IntAct",
        licence="CC BY 4.0",
        url="https://www.ebi.ac.uk/intact/about",
        restricted=False,
        redistributable=True,
        citation=(
            "del Toro N et al. The IntAct database: efficient access to fine-grained "
            "molecular interaction data. Nucleic Acids Res 2022"
        ),
    ),
    "mcsa": Source(
        key="mcsa",
        name="M-CSA (Mechanism and Catalytic Site Atlas)",
        licence="CC BY 4.0",
        url="https://www.ebi.ac.uk/thornton-srv/m-csa/about/",
        restricted=False,
        redistributable=True,
        citation=(
            "Ribeiro AJM et al. Mechanism and Catalytic Site Atlas (M-CSA). "
            "Nucleic Acids Res 2018;46:D618-D623"
        ),
    ),
    "europepmc": Source(
        key="europepmc",
        name="Europe PMC",
        licence="per-article; automated access via the REST service only",
        url="https://europepmc.org/Copyright",
        restricted=False,
        redistributable=False,
        citation="Europe PMC Consortium. Europe PMC. Nucleic Acids Res 2015",
        note=(
            "Abstracts for everything; full text only for the open-access subset. "
            "Bulk download from the website is prohibited and research use does not clear it."
        ),
    ),
    "cocoputs": Source(
        key="cocoputs",
        name="CoCoPUTs (FDA HIVE)",
        licence="not stated on the resource; likely US public domain (unverified)",
        url="https://dnahive.fda.gov/dna.cgi?cmd=codon_usage",
        restricted=False,
        redistributable=False,
        citation=(
            "Alexaki A et al. Codon and Codon-Pair Usage Tables (CoCoPUTs). "
            "J Mol Biol 2019;431:2434-2441"
        ),
        note="Used in place of Kazusa, whose tables have been frozen since GenBank 160.0 (15 June 2007).",
    ),
    "elm": Source(
        key="elm",
        name="Eukaryotic Linear Motif resource",
        licence="non-commercial; download and redistribution permitted",
        url="http://elm.eu.org/media/Elm_academic_license.pdf",
        restricted=True,
        redistributable=True,
        citation="Kumar M et al. ELM in 2024. Nucleic Acids Res 2024",
    ),
    "cadd": Source(
        key="cadd",
        name="CADD",
        licence="free for non-commercial use; commercial needs a UW CoMotion licence",
        url="https://cadd.gs.washington.edu/download",
        restricted=True,
        redistributable=False,
        citation="Schubach M et al. CADD v1.7. Nucleic Acids Res 2024",
    ),
    "revel": Source(
        key="revel",
        name="REVEL",
        licence="free for non-commercial use",
        url="https://sites.google.com/site/revelgenomics/",
        restricted=True,
        redistributable=False,
        citation="Ioannidis NM et al. REVEL. Am J Hum Genet 2016;99:877-885",
    ),
    "polyphen2": Source(
        key="polyphen2",
        name="PolyPhen-2",
        licence="free for academic instruction and research use only",
        url="http://genetics.bwh.harvard.edu/pph2/dokuwiki/license",
        restricted=True,
        redistributable=False,
        citation="Adzhubei IA et al. PolyPhen-2. Nat Methods 2010;7:248-249",
    ),
    "dbnsfp": Source(
        key="dbnsfp",
        name="dbNSFP (academic branch)",
        licence="academic use; component predictors keep their own terms",
        url="https://www.dbnsfp.org/",
        restricted=True,
        redistributable=False,
        citation="Liu X et al. dbNSFP v4. Genome Med 2020;12:103",
        note=(
            "The academic branch bundles 46 predictors as a convenience. It is not a "
            "licence grant: each component's terms still bind the user."
        ),
    ),
    "prosite": Source(
        key="prosite",
        name="PROSITE",
        licence="CC BY-NC-ND 4.0; no fee for academic users",
        url="https://prosite.expasy.org/prosite_license.html",
        restricted=True,
        redistributable=False,
        citation="Sigrist CJA et al. New and continuing developments at PROSITE. Nucleic Acids Res 2013",
        note=(
            "Unresolved: the ND term forbids derivatives while the licence page says "
            "academic reuse is unrestricted. Ask SIB before redistributing derived patterns."
        ),
    ),
}

#: Sources that are refused outright, with the reason. Checked by the CLI so that
#: asking for one gets an explanation rather than a silent omission.
EXCLUDED: dict[str, str] = {
    "phosphositeplus": (
        "PhosphoSitePlus terms (effective July 2026) withhold any right to download "
        "data from the site absent a separate written agreement with Cell Signaling "
        "Technology, with no commercial qualifier, so research use does not clear it. "
        "PTM sites come from UniProt MOD_RES instead."
    ),
    "cosmic": (
        "COSMIC blocks this twice over. Academic Use requires a charitable, "
        "educational or scientific organisation, and clause 4.6 forbids every "
        "licensee from using COSMIC data to train AI models without written consent. "
        "Somatic data comes from cBioPortal and TCGA open data instead."
    ),
}


def default_sources() -> list[Source]:
    return [s for s in SOURCES.values() if not s.restricted]


def restricted_sources() -> list[Source]:
    return [s for s in SOURCES.values() if s.restricted]


def citation_for(keys: Iterable[str]) -> list[str]:
    """Citations for the sources that actually contributed, in registry order."""
    wanted = set(keys)
    return [s.citation for s in SOURCES.values() if s.key in wanted]
