# Data sources, licences and eligibility

`mutandis`'s own code is MIT (see `LICENSE`). **The data it retrieves is not.** The MIT grant on
this code says nothing about the terms attached to the data sources below, and those terms follow
the data rather than the code. If you run this tool, you are the licensee of whatever it fetches.

This file is the authoritative list. It is kept in step with `src/mutandis/sources.py`, which
carries the same terms in machine-readable form and prints them before first use of any
restricted source.

Licence facts below were read from the live pages on 2 December 2026; see `SCOPING.md` section 8
for the full analysis and the quoted terms. Licences change — re-check before relying on any of
them.

## Default sources: open for any use, commercial included

The tool is designed to be fully useful with nothing but these. No flag is needed.

| Source | Licence | Notes |
|---|---|---|
| UniProtKB | CC BY 4.0 | Sequence, features, evidence codes. The spine of the tool |
| RCSB PDB | CC0 1.0 | Archive data and programmatic APIs alike |
| AlphaFold DB | CC BY 4.0 | Explicitly "available for academic and commercial use" |
| ProtVar | CC BY 4.0 | EMBL-EBI. Serves other people's predictions; this tool asks it for AlphaMissense alone. Read 3 December 2026 |
| FoldX ddG (via ProtVar) | CC BY 4.0 as ProtVar's own data | EMBL-EBI ran FoldX v5.0 over the human AlphaFold models; this tool reads the published values and runs no force field. Read 3 December 2026 |
| AlphaMissense | CC BY 4.0 | DeepMind's predictions, reached through ProtVar. Not approved for clinical use, by its own terms. Read 3 December 2026 |
| MobiDB | CC BY 4.0 | Disordered regions and the binding elements inside them. Read 3 December 2026. See the ELM caveat below |
| DisProt | CC BY 4.0 | Reached through MobiDB. Curated disorder and binding regions |
| IntAct | CC BY 4.0 (data), Apache 2.0 (software) | Curated molecular interactions |
| BioGRID | MIT | "100% freely available to both academic and commercial users" |
| STRING | CC BY 4.0 | Access terms explicitly permit RAG, MCP servers and model training |
| M-CSA | CC BY 4.0 | Curated catalytic residues and mechanisms |
| ThermoMPNN | MIT | ddG prediction, local inference |
| ClinVar | US Government, no fee; attribution requested | Human germline assertions |
| gnomAD | CC0 (primary data) | **Not** its SpliceAI annotations — see below |
| Europe PMC | Per-article; see restrictions below | Literature retrieval, preprints included. Each article's own licence is printed beside its claim |
| CoCoPUTs (FDA HIVE) | Not stated on the resource | Likely US public domain; unverified. Codon usage tables |

## Restricted sources: opt-in, off by default

Each requires an explicit flag. The tool prints the terms the first time you enable one. **All of
these are free for non-commercial research use and none is free for commercial use** without a
separate licence, so enabling them asserts that you are eligible.

| Source | Flag | Licence | Who qualifies |
|---|---|---|---|
| CADD | `--enable-cadd` | Free for "all non-commercial applications" | Non-commercial use; commercial needs a UW CoMotion licence |
| REVEL | `--enable-revel` | "freely available for non-commercial use" | As above; commercial by contact |
| PolyPhen-2 | `--enable-polyphen2` | "free for academic instruction and research use only" | Academic/research; commercial licence sold separately |
| dbNSFP 'a' branch | `--enable-dbnsfp` | Academic branch; bundles 46 predictors | Academic use. The branch is a convenience, **not** a licence grant — component terms still bind you |
| SpliceAI | `--enable-spliceai` | Models CC BY-NC 4.0 "for academic and non-commercial use"; precomputed annotations "free for academic and not-for-profit use"; code PolyForm Strict 1.0.0 | Academic/non-profit. Repository archived 20 April 2026 |
| PROSITE | `--enable-prosite` | CC BY-NC-ND 4.0; "No license fee is charged to academic users" | Academic. **Unresolved:** the ND label forbids derivatives while the page says there is no restriction on academic reuse. Ask SIB before redistributing derived pattern files |
| ELM | `--enable-elm` | Non-commercial; download **and distribution** permitted | Non-commercial. The only restricted source whose terms permit redistribution, so the only one that may be vendored |

## One source reached through another: MobiDB

MobiDB is CC BY 4.0 and so is its own content, but it is an aggregator. The curated binding
regions it serves were drawn by DisProt, ELM, DIBS, IDEAL, MFIB, LMPID and MoMAP, and **ELM is
non-commercial** while the others are not. MobiDB offers merged keys (`curated-lip-merge`,
`curated-lip-priority`) that combine them, and this tool does not read those: a merged region
cannot be attributed, and an unattributable region cannot be licence-checked.

Instead every binding element is read from its own per-resource key and printed beside the name of
the resource that drew it, and any region contributed by ELM is marked non-commercial in the
report. A commercial user can therefore see exactly which lines they may rely on. This is the one
place in the tool where a CC BY source can hand you non-commercial content, so it is handled by
attribution rather than by a flag.

## One source reached through another: AlphaMissense

The same shape as MobiDB, with a simpler answer. ProtVar is an EMBL-EBI service that serves
predictions it did not make, and its score endpoint returns AlphaMissense, EVE, ESM1b and popEVE
together. AlphaMissense states its terms: the predictions are CC BY 4.0, and DeepMind's own
disclaimer is that they carry varying confidence and are not approved for any clinical use. The
others do not all state terms this tool could pass on to the person running it.

So the request names AlphaMissense (`type=AM`) rather than asking for everything and printing one
of them. A score whose terms are unknown is never retrieved, and both ProtVar and AlphaMissense are
cited whenever a number from this route appears in a report.

## Software this tool does not run: FoldX

FoldX is licensed software, free for academic use and sold commercially, and none of that binds this
tool, because this tool never runs it. Per the ProtVar paper's methods, EMBL-EBI ran FoldX v5.0's
BuildModel command over every possible substitution at every position of every human AlphaFold
model and publishes the results. What is retrieved here is therefore ProtVar's data under ProtVar's
terms, in the same way that a figure computed with licensed software is the author's to publish.

The distinction matters in one direction only. Anyone who wants to compute a ddG for a protein
ProtVar does not cover needs their own FoldX licence, and this tool will not help them to that: it
reports the absence instead.

## Excluded sources, and why

These are not integrated and will not be. Research use does not clear either of them.

- **PhosphoSitePlus.** Its terms (effective July 2026) withhold any right "to download any Data or
  other content from the Site", with no commercial qualifier, absent "a separate written agreement"
  with Cell Signaling Technology. No academic download route was found. PTM sites come from
  UniProt `MOD_RES` instead, with ELM for motifs.
- **COSMIC.** Two independent blocks. Academic Use requires an organisation whose primary purpose
  is charitable, educational or scientific, so research at a for-profit company is commercial with
  no product condition. And regardless of eligibility, clause 4.6 binds every licensee: "Licensee
  must not use data from COSMIC to train any Artificial Intelligence models without express
  written consent." Redistribution is separately barred. Somatic data comes from cBioPortal/TCGA
  open data instead.

## Standing rules

1. **Restricted data is used for retrieval only, never for training or fine-tuning any model.**
   Everything else here is reversible by swapping a dependency; a trained model is not.
2. **Nothing is vendored into this repository except ELM**, whose terms permit redistribution.
   Every other source is fetched at runtime under your own registration, so the licence burden sits
   with the person who accepted the terms.
3. **Europe PMC** permits automated retrieval only through its own OAI, REST, SOAP and bulk
   services, and only over the open-access subset, where per-article licences differ. Bulk
   downloading from the main site is prohibited on copyright grounds, which research use does not
   clear. This tool reads abstracts for everything and full text only for the open-access subset.
4. **Text retrieved from Europe PMC is sent to a language model for inference when,
   and only when, you pass `--literature`.** The step is off by default and needs your
   own API key. Three things follow from that, and they are yours to weigh:
   per-article licences in the open-access subset differ, and some are CC BY-NC or
   CC BY-NC-ND, so a commercial user has a question to answer that an academic user
   does not. The report prints each article's licence as Europe PMC states it, and
   names the no-derivatives case explicitly: the quotes it prints are quotations,
   the one-line reading beside them is the model's paraphrase, and whether a
   paraphrase of a no-derivatives article is a derivative is not settled. This tool
   surfaces the licence rather than deciding the question, in the same way it leaves
   PROSITE's ND label unresolved above. Separately,
   abstracts of closed-access papers are retrieved through the Europe PMC API, as its
   terms require, and the text of one is sent to your model provider; and retention
   and training terms are the provider's, not this tool's, so read them before
   running the step on anything you consider restricted. This tool trains nothing and
   sends nothing anywhere else. The report names the model that ran.
5. **Scheduled checks (`--check`) retrieve the same records on a timer.** They use the same
   public APIs under the same terms, with no bulk download and no scraping, and they are the
   only part of the tool that runs unattended. Keep the interval honest: UniProt and Europe
   PMC release on a cycle of weeks, so a weekly check costs one small set of requests per
   watched mutation and loses nothing, while a frequent one would only spend EBI's capacity.
   The watch never sends anything to a language model, whatever the baseline was run with.

6. **Zoogle / Arcadia Science** is not integrated. If it is added later, use the published dataset
   under its own licence and do not scrape the web portal: Arcadia's site terms grant only
   "personal, noncommercial use" and restrict building a "similar or competitive" service.

## Attribution

Please cite the sources you actually used. CC0 and public-domain dedications remove the legal
requirement, not the scientific obligation. `mutandis` prints the citation list for every source
that contributed to a report.
