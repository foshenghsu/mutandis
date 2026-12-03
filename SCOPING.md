# Point mutation effect tool — scoping and design

Status: scoping document, and the design record for the code that now exists.

> **Revision 3 — the MVP is built, and has outgrown this document in two places.** A working
> tool is in this repository: see [README.md](README.md). It covers the forward assessment across
> all four questions for any organism, with evidence tiers, sequence verification, AlphaFold
> geometry, conservation across the UniRef50 cluster, the protein's own interaction surface, and
> site-directed mutagenesis primers against your construct. Two things section 12 asked for and
> did not expect this early are done: **conservation scoring** is in, and so is the
> **literature path** — `--literature` searches Europe PMC and has a language model read what
> comes back, with every claim carrying a verbatim quote that is checked against the retrieved
> text and discarded if it is not there. One thing section 12 did not ask for at all is also
> done: a **watch**. `--watch` records what the evidence looked like, and `--check` reports the
> four changes that would change a decision — a revised sequence, a retracted paper, a moved
> evidence tier, a new record at the position — and stays silent otherwise. The sequence case is
> the reason it exists: when UniProt renumbers an entry, every primer and conclusion downstream
> is wrong and nothing in the field says so. The remaining real gap against section 12 is the
> **reverse design mode**. What the tool does not do is listed in the README's limitations
> section and in every report it generates. Sections 3, 4.3, 6 and 10 below describe the intended
> end state, not the current code.

> **Revision 2 — what moved, so you need not re-read all of it.** Two premises changed after the first draft.
> **(a) This is research-use-only, not a commercial product.** That reopens most of the licence analysis, but less cleanly than it sounds: see the reframe at the head of section 8, the rewritten 8.1–8.3, and the revised third finding in section 1.
> **(b) Claude Science shipped on 30 June 2026** and is the obvious way to deliver this, which shrinks the build a lot: new section 9.2, with the MVP recut in section 12.
> Changed in this revision: **1**, **2.4**, **6.1** (Zoogle, and how it composes with cross-species transfer), **8** (rewritten, with a new 8.0 and a reversibility footnote), **9** (new 9.2 on Claude Science), **12** (recut, with revised effort), **13**. Lightly amended where a sentence was premised on selling it — each marked inline as *(Revision 2: …)*: **3.3** FoldX, **3.5** ELM, **4.4** SpliceAI, **5** PROSITE and ConSurf, **7** item 1.
> New **section 14**: the `MUTAGEN` coverage test, run over twelve proteins from your own fields. It is the most decision-relevant page in the document, and it reverses the hedge in section 7 item 1 — read it even if you read nothing else.
> Added in revision 1: **2.2**, after I tested ProtVar's live API.
> Substantively unchanged: **10, 11** — the confidence model and the limitations survive every premise change, because they turn on science rather than licensing. The core recommendation did not change either; it got cheaper to act on.
> **Settled since the first draft:** the project is personal and open source, which resolves the eligibility question in 8.0 in your favour, FoldX excepted.

Date of research: 2 December 2026. Every licence and benchmark claim below was read from a live page on that date, and the URL is given. Where a page did not render or refused the fetch, it says so rather than filling the gap from recall.

---

## 1. The short version

You asked for a tool that takes a protein and a point mutation and tells a scientist five things — effect on function, on structure, on protein–protein interactions, on post-translational modifications, and the codon-level consequences — then synthesises databases and literature into a prediction with a confidence score, and runs in reverse to recommend mutations for a chosen outcome.

Four findings change the shape of the project.

**First, the forward mode is largely built already, for human proteins.** EMBL-EBI's ProtVar 2.0 aggregates AlphaMissense, CADD, ESM-1b, popEVE, FoldX ΔΔG computed on AlphaFold models for 208,792,558 mutations, Missense3D, pocket predictions, protein–protein interface annotations, UniProt binding/active/transmembrane/PTM/domain features, ClinVar/dbSNP/COSMIC identifiers and gnomAD allele frequencies. It is CC BY 4.0, it has a REST API, and it ships an MCP server. If you build a human-protein variant annotation aggregator, you are rebuilding ProtVar. ([ProtVar about](https://www.ebi.ac.uk/ProtVar/about), [release notes](https://www.ebi.ac.uk/ProtVar/release), [predictions help](https://www.ebi.ac.uk/ProtVar/help#predictions))

**Second, the real gaps are specific and they are yours.** ProtVar is human-only, and it refuses a non-human accession with an explicit error. It does no reverse design, no codon or construct work, and nothing on enzyme mechanism. It presents scores side by side without reconciling them or explaining a call. I tested every one of these claims against its live API rather than leaving them as assumptions — section 2.2 has the results, and all of them held, with the non-human gap getting sharper. Your own bench history — bacterial secretion systems, six crystal structures, heavy site-directed mutagenesis — sits exactly in the space ProtVar does not cover.

**Third, research-use-only reopens most of the licence problem — but the distinction is sharper than "RUO" suggests.** Research-use-only, in the sense used on research reagents, means "not for clinical or diagnostic use". That is a *different axis* from academic-versus-commercial, which is what these licences actually turn on. Several of them classify research done inside a for-profit company as commercial, with no product, sale or productisation condition attached. So the answer turns on **who builds it**, not on what it is for. Under a personal or academic reading, CADD, REVEL, PolyPhen-2, PROSITE, ELM, SpliceAI, Rosetta, ConSurf and the complete dbNSFP all open up, and that unlocks two axes I had deferred purely on licensing. PhosphoSitePlus and COSMIC stay shut either way. Section 8 works through each one and says which is which.

**Fourth, Claude Science changes what you should build, not merely how.** Anthropic shipped Claude Science on 30 June 2026: a local workbench with a coordinating agent, more than 60 curated skills and connectors pre-configured for structural biology and proteomics, native 3D structure rendering, managed HPC and GPU compute, a reviewer agent that checks citations and flags untraceable numbers, and UniProt, PDB, Ensembl, ClinVar and the preprint servers already wired in. It takes user-supplied pipelines as reusable skills. Most of the scaffolding I costed in the first draft — literature retrieval, narrative generation, structure display, compute management, citation checking — already exists. What remains is the mutation-specific reasoning, and that is a skill rather than an application. Section 9.2 ([announcement](https://www.anthropic.com/news/claude-science-ai-workbench)).

My recommendation: **build the enzyme-and-construct tool, not the variant annotation tool, and build it as a Claude Science skill rather than a standalone CLI.** Scope it to "I am about to make this mutant — what will happen, and how do I build it", target any organism rather than human clinical variants, and treat ProtVar's API as an upstream dependency for the human case instead of a competitor. Same reasoning as before; a fraction of the scaffolding, and it lands where your users already work. Section 12 cuts an MVP on that basis.

One caution the testing added, and it is a real one. UniProt already carries curated site-directed mutagenesis outcomes as a structured `MUTAGEN` field, for 28% of reviewed human proteins and 22% of reviewed *E. coli* proteins. So "we read the literature for you" is a weaker pitch than I had written, because for the best-studied proteins a database join answers it. The durable pitch is narrower and better: for *E. coli* and every other non-human organism, nobody serves any of this at all.

---

## 2. Prior art, honestly

### 2.1 ProtVar (EMBL-EBI) — the closest thing to your forward mode

Read from [the about page](https://www.ebi.ac.uk/ProtVar/about) and [release notes](https://www.ebi.ac.uk/ProtVar/release):

| What it holds | Stated figure |
|---|---|
| Genomic–protein mappings | 169,448,264 |
| SwissProt proteins mapped | 19,198 (>93% coverage) |
| Variant IDs (dbSNP, ClinVar, COSMIC) | 1,005,152,518 |
| gnomAD allele frequencies | 52,176,766 coding SNV and multi-SNV |
| Stability predictions (FoldX v5.0 on AlphaFold2) | 208,792,558 |
| Protein–protein interactions | 68,756 |
| Pocket predictions | 109,599 high confidence / 547,401 total |

Predictors integrated: Conservation (ScoreCons on UniRef90), AlphaMissense, CADD v1.7, ESM-1b, popEVE, FoldX ΔΔG, Missense3D. It has advanced filtering on binding/active/transmembrane sites, PTMs, domains and disease association. Data release 2.1 added popEVE (2025.03) and Missense3D (2026.02), and moved COSMIC v99 → v103. Licence: CC BY 4.0, "except where otherwise noted". It has an API, 100K-row download jobs, and a published MCP server for agent access.

This covers your questions 1, 2 and 3 at the annotation level, and question 4 at the "is there a PTM annotated here" level. It is free, maintained by the UniProt function team, and cited (Stephenson et al., *Nucleic Acids Research* 2024, [doi:10.1093/nar/gkae413](https://doi.org/10.1093/nar/gkae413)).

What it does not do: non-human proteins; any reverse or design mode; codon usage; literature retrieval or synthesis; a single reconciled call with a confidence score (its Score Radar shows the tools side by side and colours the average, which is explicitly marked "experimental"); enzyme mechanism or catalytic-site reasoning beyond the UniProt active-site flag.

### 2.2 What happened when I ran mutations through it

Tested 2 December 2026 against the live ProtVar 2.0 REST API (Swagger at [/ProtVar/api](https://www.ebi.ac.uk/ProtVar/api)). Four cases, chosen to probe the gaps claimed above rather than to confirm them.

**TP53 R175H, the canonical hotspot.** A single `GET /function/P04637/175` returns the entire UniProt record — function comments with every PubMed ID, features with ECO codes intact — *and*, in the same response, the keys `pockets`, `foldxs`, `interactions`, `conservScore`, `eveScore`, `esmScore`, `popEveScore` and `m3dPred`. One call, full annotation plus every prediction. `GET /mapping?q=P04637 175 R H` resolves a protein-level query down to chr17:7675088 C>T, gives the codon change `cGc → cAc` at codon position 2, and enumerates every isoform with its own position — 175 in the canonical, 16 in A0A087WXZ1, 43 in isoform 9, 168 in S4R334. **This is better than I credited it.** The isoform-mapping problem I call the most underestimated line in the project (section 8.4) is already solved here, for human.

**Prior mutagenesis is already a structured database field, and this is the finding that most weakens my case.** For carbonic anhydrase 2 His94, `GET /function/P00918/94` returns a `MUTAGEN` feature reading "Strongly reduced CO(2) hydrase and p-nitrophenyl acetate esterase activities, impaired stability of zinc binding" with `ECO:0000269`, alongside a `BINDING` feature at 94 carrying twenty-three independent experimental citations, and a `VARIANT` feature "in OPTB3; partial loss of activity". UniProt's `MUTAGEN` features are curated site-directed mutagenesis results. So "has anyone mutated this residue, and what happened" — which section 7 calls the job only a language model can do — is already answered by a database join wherever the annotation exists.

How often does it exist? Queried directly from UniProt's REST API:

| Set | Reviewed entries | With `MUTAGEN` annotation |
|---|---|---|
| Human | 20,429 | 5,788 (28%) |
| *E. coli* K-12 | 4,531 | 995 (22%) |
| All SwissProt | 576,073 | 22,208 (3.9%) |

Separately, 108,030 SwissProt entries (18.8%) carry an `ACT_SITE` annotation — two orders of magnitude more coverage than M-CSA's 1,003 curated mechanisms, which supply depth rather than breadth.

Those numbers argue both ways, so read them twice. For the well-studied proteins people actually mutate, roughly a quarter already have curated mutagenesis results, which makes the literature-reading pitch weaker than I first wrote. But ***E. coli* has 22% coverage across 4,531 reviewed proteins, and ProtVar will not serve one byte of it** — which is the strongest evidence yet for the pivot recommended in section 1.

**Non-human fails hard, as claimed.** `GET /mapping?q=P0A6F5 100 A V` returns `{"type":"ERROR","text":"P0A6F5 is not a human UniProt accession. "}`, and `GET /score/P0A6F5/100` returns `[]`. This is a design decision rather than a coverage gap: the whole system is keyed on human genomic coordinates.

**Two quality problems worth building against.** First, the FoldX output includes physically implausible magnitudes. At position 175 the API returns ΔΔG of 23.76 kcal/mol for R175Y, 15.83 for R175W and 15.38 for R175F, against 0.52 for R175P and 0.83 for R175V. Single-substitution values above roughly 10 kcal/mol in a folded domain are an artefact of rigid-backbone repacking, not an estimate, and nothing in the response flags them. To its credit every record carries its `plddt` (96.38 here), so the structural-confidence discount is at least possible. Second, where no usable structure exists the endpoint returns **HTTP 404 with an empty body**: `GET /prediction/foldx/P04637/15`, in p53's disordered N-terminal domain, does exactly that. Declining to predict is the right call; returning it as a 404 indistinguishable from an error is not.

**It also silently drops information you would want.** ProtVar reports CA2 His94 with an empty `description` and `"xrefs": []`. UniProt's own record for the same feature carries `featureCrossReferences: [{"database":"ChEBI","id":"CHEBI:29105"}]` — zinc. Through ProtVar you learn residue 94 binds something; through UniProt you learn it binds the catalytic zinc. For an enzymologist that is the entire point, and it is a concrete reason to read UniProt directly rather than through ProtVar.

**Revised verdict.** ProtVar is a better product than my first pass assumed, and it is the right upstream dependency for human missense variants — do not rebuild it. Its interaction layer is also richer than expected: `GET /prediction/interaction/{acc}/{pos}` returns predicted complex models with pDockQ confidence and full interface residue lists for both partners. But note precisely what that is. At TP53 175 it returned predicted pairings with pDockQ between 0.27 and 0.49, and the canonical MDM2 interaction was not among the first results. These are modelled complexes of predicted pairs, not curated interactions, and the response does not distinguish the two — which is exactly the tiering problem section 3.4 warns about. Every gap listed in section 2.4 survived the test, and the non-human one got sharper.

### 2.3 The rest of the field

**dbNSFP** bundles, by its own page, "46 prediction algorithms" and "9 conservation scores" into one tabix-indexed file — SIFT, PolyPhen-2, REVEL, CADD, MetaRNN, PrimateAI, ESM1b, EVE, AlphaMissense, MutPred, MPC, BayesDel, VARITY and more. This matters practically: one integration replaces dozens. It ships two branches, and only one is commercially usable. See section 8. ([dbNSFP](https://sites.google.com/site/jpopgen/dbNSFP))

**Ensembl VEP** is the free backbone everyone else builds on. Its plugin list includes AlphaMissense, dbNSFP, CADD, EVE, PrimateAI, SpliceAI, IntAct, MaveDB, Mastermind, AVADA, mutfunc (stability and interaction interfaces), MechPredict (dominant-negative / gain-of-function / loss-of-function) and a ProtVar plugin exposing ddG, pockets and PPI interfaces. If you need a variant-to-protein annotation pipeline, this is it. ([VEP](https://www.ensembl.org/info/docs/tools/vep/index.html), [plugins](https://jun2026.archive.ensembl.org/info/docs/tools/vep/script/vep_plugins.html))

**MutPred2** is the closest existing thing to mechanistic reasoning. Its own page: it "predicts their impact on over 50 different protein properties and, thus, enables the inference of molecular mechanisms of pathogenicity", with companion tools MutPred-PPI for interaction effects and MutPred Splice. Limits: web form caps at 100 substitutions, standalone needs about 50 GB disk and **MATLAB release 2017b or earlier**. That MATLAB dependency is why nobody has built on it. ([MutPred2](http://mutpred.mutdb.org/))

**VarSome** (Saphetor) integrates "more than 150 genomic data sources", does automated ACMG/AMP classification, and has an API. Free tier is 30 queries per hour or 100 per day; everything else is a quote. No structure, PPI, PTM or design mode stated. ([VarSome](https://landing.varsome.com/varsome))

**Mastermind** (Genomenon) is the literature-synthesis incumbent, and it is formidable: 11.2M+ full-text articles and 3.7M+ supplemental datasets indexed at sentence level, 19,000+ genes, 27.7M+ variants, against ClinVar's 3.8M. It has a free CORE tier limited to roughly 30–35 genes, a PRO tier, and a FLEX data-file tier. If your pitch is "we read the literature for you", Mastermind already does that for human clinical variants, better than you will. ([Mastermind](https://www.genomenon.com/mastermind/))

**Missense3D** classifies structural damage and is now inside ProtVar. One reported figure I could verify from a PubMed listing snippet: Missense3D-PPI specificity 84% versus Missense3D 98% ([PMID 37356905](https://pubmed.ncbi.nlm.nih.gov/37356905/)). A 2026 update extends it to AlphaFold models and protein–protein complexes ([PMID 42869221](https://pubmed.ncbi.nlm.nih.gov/42869221/)). I could not read the 2019 paper's accuracy figures — PubMed served a cookie wall — so I am not quoting them.

**Two resources you might have reached for are dead.** The EBI's VarSite now reads "The service you have requested has been retired and is no longer available" ([VarSite](https://www.ebi.ac.uk/thornton-srv/databases/VarSite/)), and ActiveDriverDB, the obvious source for PTM-disrupting variants, says "After several years of serving the research community, the ActiveDriverDB database has been retired" ([ActiveDriverDB](https://activedriverdb.org/)). The Catalytic Site Atlas is also retired, folded into M-CSA ([CSA](https://www.ebi.ac.uk/thornton-srv/databases/CSA/)).

### 2.4 The gap, stated plainly

Nothing I found does any of the following:

1. Works on **non-human proteins** with the same depth. This is the biggest gap by far. Every tool above is built for human clinical variant interpretation, because that is where the funding and the commercial incentive both sit — which is precisely why the gap has stayed open, and why a research tool is the right thing to fill it with. A microbiologist mutating a T3SS component or an enzymologist probing a catalytic triad gets nothing from VarSome. Section 2.2 puts a number on how much is being left behind: 995 reviewed *E. coli* proteins carry curated mutagenesis annotations that no tool surfaces.
2. **Reverse design** — "recommend mutations that silence this enzyme" or "mimic a known disease mutation in my model organism ortholog".
3. **Construct-level output** — the primer, the codon, the host, the thing you actually order on Monday.
4. **Mechanistic narrative that reconciles conflicting sources** and says why, rather than printing seven scores.

That is a real and useful tool. It is a smaller one than the brief described, and as a research tool it does not have to clear a commercial bar — it has to be good enough that a competent bench scientist reaches for it twice.

---

## 3. The prediction stack, question by question

### 3.1 Calibrate first: how good is the state of the art?

This is the single most useful number in the document. ProteinGym's substitution benchmark covers "~2.7M missense variants across 217 DMS assays", and its headline metric is Spearman correlation against the deep mutational scan, aggregated by UniProt ID then by functional category. Read from the repo's `Summary_performance_DMS_substitutions_Spearman.csv`, column `Average_Spearman` ([ProteinGym](https://github.com/OATML-Markslab/ProteinGym)):

| Model | Rank | Average Spearman |
|---|---|---|
| AIDO Protein-RAG (16B) | 1 | 0.518 |
| VenusREM | 2 | 0.518 |
| ESM3 open (1.4B) | 14 | 0.466 |
| SaProt (650M) | 17 | 0.457 |
| GEMME | 20 | 0.455 |
| ProtSSN (ensemble of 9) | 23 | 0.449 |
| EVE (ensemble of 5) | 26 | 0.439 |
| VESPA | 32 | 0.435 |
| Tranception L (with retrieval) | 33 | 0.434 |
| ESM2 (650M) | 45 | 0.414 |
| ESM-1v (ensemble of 5) | 47 | 0.407 |
| ESM2 (3B) | 50 | 0.406 |
| ESM2 (15B) | 52 | 0.400 |
| ESM-1b (Brandes et al. extensions) | 57 | 0.394 |
| ESM-1v (single seed) | 69 | 0.374 |
| ESM2 (35M) | 84 | 0.321 |

Three things follow. The best zero-shot predictor in the world correlates about **0.52** with a real functional assay — useful for ranking, nowhere near a substitute for measuring. Scaling does not help: ESM2 650M (0.414) beats ESM2 15B (0.400), so you should run the 650M model, not the big one. And ensembling does help: ESM-1v ensemble 0.407 against single seed 0.374, EVE ensemble 0.439 against single seed 0.432.

For AlphaMissense, I could not read the *Science* paper (403) or the PMC copy (reCAPTCHA). From DeepMind's own blog post, dated 19 September 2023: it "categorised 89% of all 71 million possible missense variants as either likely pathogenic or likely benign", "predicting 57% were likely benign and 32% were likely pathogenic", against "only 0.1%" confirmed by human experts, using "a threshold that yielded 90% precision on a database of known disease variants". The figure captions indicate ClinVar auROC above 0.9 and mean Spearman near 0.5 on experimental assays across 25 proteins; those two I read off chart descriptions, not body text, so treat them as approximate. The repo carries the authors' own warning: "The AlphaMissense Database contains predictions with varying levels of confidence, caution should be exercised in use" and "AlphaMissense has not been validated for, and is not approved for, any clinical use." ([blog](https://deepmind.google/discover/blog/a-catalogue-of-genetic-mutations-to-help-pinpoint-the-cause-of-diseases/), [repo](https://github.com/google-deepmind/alphamissense))

### 3.2 Question 1 — does the mutation enhance or disrupt function?

**What exists.** Pathogenicity predictors: AlphaMissense, CADD, REVEL, PolyPhen-2, SIFT, EVE, popEVE. Fitness predictors from sequence: ESM-1v, ESM2, GEMME, VenusREM, SaProt.

**What they cannot do, and this is the central limitation of your whole question 1.** Every one of these predicts *deviation from evolutionary expectation*. A high score means "evolution does not tolerate this", which usually means loss of function. None of them distinguishes loss of function from gain of function, and none predicts enhancement. A variant that makes an enzyme faster and a variant that unfolds it both look like "not what evolution picked". Deep mutational scanning data sometimes shows mutations above wild-type fitness, but the predictors are not trained to find them and the ProteinGym metric (rank correlation) rewards getting the bulk ordering right, not the tail.

So: **"disrupts" is predictable to roughly 0.5 Spearman. "Enhances" is not predictable.** Say that in the product. The honourable version of enhancement prediction is retrieval, not inference: has anyone reported a gain-of-function mutation at or near this position, in this protein or a homologue? That is a literature and database question, and it is where your tool can genuinely win.

One partial exception worth integrating: MechPredict, available as a VEP plugin, is built to call dominant-negative, gain-of-function and loss-of-function mechanisms. I have not verified its accuracy, so treat it as a lead rather than a component.

**MaveDB** deserves a place in the stack. It holds published deep mutational scanning datasets, and it is reachable through a VEP plugin. If a DMS experiment covering your protein exists, it beats every predictor, and the tool should say so and show the measured value rather than a prediction.

### 3.3 Question 2 — structure: silencing, disrupting or neutral

**Stability.** FoldX v5.0 is the workhorse and is what ProtVar uses. It is free for academic and non-profit research only; commercial use needs a negotiated licence, options being pay-per-use, annual, or 3/5-year, and they do not sell source code ([FoldX licensing](https://foldxsuite.crg.eu/licensing-and-services)). Rosetta ddG is also non-commercial: "For non-commercial users (academic, non-profits, government) Rosetta is available for free", and "A paid license is required for commercial users" through UW CoMotion ([Rosetta](https://www.rosettacommons.org/software/license-and-download)). ThermoMPNN is MIT-licensed and trained on the Megascale dataset, with Fireprot, S669 and SSYM also named; its README states no accuracy figure, so I am not quoting one ([ThermoMPNN](https://github.com/Kuhlman-Lab/ThermoMPNN)).

**The licence-clean stability path is ThermoMPNN, not FoldX** — and it is probably fine on the merits too, since the deep-learning ddG predictors have been closing the gap on the force-field methods. I did not verify a head-to-head figure, so that last clause is my inference and you should check it before committing. *(Revision 2: under research use, FoldX reopens if you have an institutional affiliation — see 8.2 group 2 — so this is now a preference rather than a constraint. I still recommend ThermoMPNN as the default, for the reasons in the 8.3 footnote.)*

**Structural classification.** Missense3D is the right model for your "silencing / disrupting / neutral" trichotomy, because it checks interpretable structural features rather than emitting one number: buried charge introduction, cavity creation, clash, buried proline, disulphide breakage, and so on. It now accepts AlphaFold models. Use it as a vocabulary even if you reimplement the checks.

**Caveat about ΔΔG on predicted structures.** ProtVar computes FoldX on AlphaFold2 models. That is pragmatic and it is what you will do too, but it carries a real error term: a ΔΔG from a model with pLDDT 60 is close to meaningless, and ProtVar exposes pLDDT and PAE precisely so you can discount it. Your tool must propagate that — a ddG without the local pLDDT beside it is a misleading number. With six PDB depositions behind you, you already know this; most users do not.

### 3.4 Question 3 — protein–protein interactions

**Data.** IntAct is CC BY 4.0 for data and Apache 2.0 for software ([IntAct licence](https://www.ebi.ac.uk/intact/about#license_privacy)). BioGRID is MIT: "All data provided are 100% freely available to both academic and commercial users under the MIT License", apparently monthly releases, current directory BIOGRID-5.0.264 ([BioGRID downloads](https://downloads.thebiogrid.org/BioGRID)). STRING is CC BY 4.0, and its access page explicitly covers AI applications including RAG, MCP servers and model training, with attribution as the only condition — v12.5 current since 29 September 2026, major versions every two to three years ([STRING access](https://string-db.org/cgi/access)). All three are usable commercially. That is the cleanest part of the whole data landscape.

**Prediction.** SKEMPI 2.0 is the benchmark: 7,085 mutations with measured changes in binding thermodynamics and kinetics on solved complexes, under a CC BY 4.0 badge ([SKEMPI 2.0](https://life.bsc.es/pid/skempi2/)). mCSM-PPI2 is a web server only — no API described on its pages, no stated accuracy, no licence statement beyond an "Open Knowledge" badge ([mCSM-PPI2](https://biosig.lab.uq.edu.au/mcsm_ppi2/)). That makes it unusable as a programmatic dependency.

**The honest limitation.** Interface ΔΔG prediction requires a structure *of the complex*. For most proteins you do not have one. AlphaFold-Multimer or Boltz-style predictions can supply one, but then you are stacking a prediction on a prediction and the error compounds. So the realistic tier for question 3 is:

1. Complex structure exists → compute interface ΔΔG, report it.
2. No complex, but the residue is in a known interface (IntAct/ProtVar interface annotation, or a mapped homologous complex) → say "this residue is at the X interface, mutation plausibly affects binding", with no number.
3. Neither → report known partners from IntAct/BioGRID/STRING and decline to predict.

Resist the urge to give a number in cases 2 and 3.

### 3.5 Question 4 — post-translational modifications

This is the axis with the worst data situation, and you should know that before you plan around it.

**PhosphoSitePlus is not available to you.** Its terms, effective July 2026, grant a right to "access, view, and utilize the Site solely in connection with User's ordinary internal research purposes", and then state explicitly that the licence "does not provide User any right, implied or otherwise, (i) to use the Site for commercial purposes other than as necessary to Use the Site for internal research use or (ii) to download any Data or other content from the Site." Downloading the data requires "a separate written agreement" ([PSP terms](https://www.phosphosite.org/psp/legal/terms-and-conditions)). This is stricter than the CC BY-NC-SA 3.0 that secondary sources still report. Do not build on it, in either an academic or a commercial product, without a signed agreement.

**The replacement is UniProt's own PTM annotation,** which is CC BY 4.0, is in the same record as everything else you need, and carries evidence codes (section 10). It is less complete than PhosphoSitePlus but it is clean and free.

**ELM is non-commercial — which under research use means it is available to you.** Its site footer, on every page, reads: "ELM data can be downloaded & distributed for non-commercial use according to the ELM Software License Agreement" ([ELM](http://elm.eu.org/)). Short linear motifs are exactly what you want for question 4. *(Revision 2: this was the single biggest loss in the commercial reading, and it is now the single biggest gain. Note the footer permits **distribution** as well as download for non-commercial use, so ELM is the one restricted source you may safely bundle — see 8.3. If this ever goes commercial, the fallback is regex-matching published consensus sequences you assemble yourself, which is real work and lower quality.)*

**Prediction.** GPS 6.0 does kinase-specific phosphosite prediction, pre-trained on "490,762 non-redundant p-sites in 71,407 proteins" with "577 PK-specific predictors", last updated 1 December 2026. Its pages claim "a much higher accuracy" than competitors but state no number, and its thresholds are set by estimated false-positive rate (Ser/Thr 2%/6%/10%, Tyr 4%/9%/15%) derived from a near-negative set rather than measured true negatives. No licence is stated on the pages read ([GPS 6.0](http://gps.biocuckoo.cn/)). MusiteDeep's site did not render.

**The tractable version of question 4.** Do not predict PTMs de novo. Ask three retrieval questions instead: (a) is the mutated residue itself an annotated modification site, (b) does the mutation fall inside the ±7-or-so residue window of a known kinase recognition motif, and (c) does the mutation create a new S/T/Y or K where a motif match now appears. Answering (a) from UniProt is reliable and cheap. Answering (b) and (c) is where you will be tempted to over-claim; gate them behind an explicit "predicted motif, unverified" label.

### 3.6 Question 5 — codon usage

Treated separately in section 4, because it is the part of your brief most likely to go wrong.

---

## 4. Codon usage, worked through

Your brief lists codon usage alongside the four protein-level questions, which implies it is a fifth prediction axis. It is not — or rather, it is two different things that have been collapsed into one, and keeping them apart is most of the design work.

**A synonymous codon change does not alter the protein.** Whatever effect it has runs through the nucleic acid: translation elongation rate and tRNA supply, mRNA folding and stability, co-translational folding, and splicing. So it cannot be scored on the same axis as a missense change, and it must not be shown in the same confidence number.

### 4.1 The two jobs

**Job A — experimental design guidance, for making the construct.** The scientist has decided on, say, D156A. They now need to build it. Here codon usage is deterministic, immediately useful, and nobody else in the prior art does it:

- Which codon to use for the new residue, given the expression host (*E. coli*, insect, HEK/CHO, yeast, *in vitro*).
- Whether the chosen codon creates or destroys a restriction site, which matters for screening.
- Whether the mutagenesis primer has a sane Tm and GC content, and whether the edit creates a hairpin or a long homopolymer run.
- Whether a silent diagnostic site can be introduced nearby for cheap screening.
- Whether the codon change accidentally alters a splice site, for a construct destined for a mammalian expression system with intronic sequence.

This is the part a bench scientist would actually use next week. It is also the part that is easy to get right.

**Job B — a prediction axis for synonymous variants the user did not choose.** The user has a synonymous SNP from a patient or a screen and wants to know whether it matters. This is a genuine and much harder prediction problem, and it belongs in a separate output block with its own, lower, confidence.

Say both of these in the product. Do not blend them.

### 4.2 Codon usage tables — Kazusa is frozen

The Kazusa Codon Usage Database is still the one everyone cites and links. Its own front page states its data source as **"NCBI-GenBank Flat File Release 160.0 [June 15 2007]"**, covering 35,799 organisms and 3,027,973 CDS ([Kazusa](https://www.kazusa.or.jp/codon/)). It has not been refreshed in roughly nineteen years, and no licence is stated on the page. Using it in 2026 means using 2007 sequence sampling, which for anything other than the best-sampled model organisms is a real problem.

**Use CoCoPUTs instead.** The FDA's HIVE hosts codon, codon-pair and dinucleotide usage for "all species with available sequence information in GenBank and RefSeq", prioritising RefSeq assemblies where present, plus TissueCoCoPUTs (52 human tissues from GTEx), CancerCoCoPUTs (32 tumour types from TCGA), an embryo mouse set, and as of 2026 a cell-lines set. It states it is "regularly updated" but gives no version or release date, and states no licence; there is a downloads tab with a readme, and no account is needed ([CoCoPUTs](https://dnahive.fda.gov/dna.cgi?cmd=cuts_main)). Primary paper: Alexaki et al., *J Mol Biol* 2019;431(13):2434-2441, [doi:10.1016/j.jmb.2019.04.021](https://doi.org/10.1016/j.jmb.2019.04.021). The companion commentary is literally titled "The Kazusa codon usage database, CoCoPUTs, and the value of up-to-date codon usage statistics" (Holcomb et al., *Infect Genet Evol* 2019;73:266-268, [doi:10.1016/j.meegid.2019.05.010](https://doi.org/10.1016/j.meegid.2019.05.010)) — I could not read the full text, both publishers refused the fetch, so I am relying on the title and the HIVE page's own statements.

The cell-line and tissue tables are a quietly valuable feature. If someone expresses in HEK293 or CHO, the matching cell-line table is a better reference set than a whole-organism average.

**Licence gap to close before shipping:** neither Kazusa nor CoCoPUTs states a licence on the pages I read. CoCoPUTs is US FDA work, which is likely public domain, but that is my inference and it needs confirming by email (a contact address is on the HIVE page).

### 4.3 CAI and tAI — what they measure, and their limits

CAI (Sharp & Li 1987, *Nucleic Acids Res* 15(3):1281-95, [doi:10.1093/nar/15.3.1281](https://doi.org/10.1093/nar/15.3.1281)) "uses a reference set of highly expressed genes from a species to assess the relative merits of each codon", and computes the geometric mean of each codon's usage relative to the most-used synonym. tAI "focuses on translational efficiency by taking tRNA levels into account". Both characterisations are quoted from Zeng, Aptekmann & Bromberg, *Nucleic Acids Res* 2021;49(22):12673-12691 ([open access](https://academic.oup.com/nar/article/49/22/12673/6446531)).

Their shared limitation is in that definition: **CAI depends on an arbitrary reference set of "highly expressed" genes, and tAI depends on tRNA gene copy number as a proxy for actual tRNA abundance.** Change the reference set and CAI changes. tRNA copy number is a poor proxy in differentiated tissues and under stress. Neither has a published accuracy figure against measured expression that I could find, and I searched for a limitations review and found none. So report CAI as a relative comparison between your candidate codons in a stated host, never as an absolute "this will express well". A single-codon change in a long gene moves whole-gene CAI by almost nothing anyway — which is itself worth telling the user, because it stops them over-interpreting the number.

### 4.4 Synonymous variants are not reliably silent

The canonical case is MDR1/ABCB1. Kimchi-Sarfaty et al., *Science* 2007;315(5811):525-8 ([doi:10.1126/science.1135308](https://doi.org/10.1126/science.1135308)) — from the abstract, "a synonymous SNP in the Multidrug Resistance 1 (MDR1) gene... nonetheless results in P-gp with altered drug and inhibitor interactions". Fung et al., *Cancer Res* 2014;74(2):598-608 ([PMID 24305879](https://pubmed.ncbi.nlm.nih.gov/24305879/)) report two synonymous changes affecting P-gp conformation and drug efflux. The full texts were behind 403s, so I have the abstracts only and have not independently confirmed the C3435T mechanism.

For prediction, **synVep** is the most defensible option: Zeng, Aptekmann & Bromberg 2021 (above), trained with positive-unlabeled learning on gnomAD-observed versus generated synonymous SNVs using two sequential XGBoost models, abstract claim **"Our method attained 90% precision/recall on a previously unseen set of variants"**, and it also separates splice-disrupting from non-splice-disrupting variants. Its own introduction notes that "all existing predictors, except CADD and DANN, are trained using 'pathogenic' variants" — a circularity worth repeating to users. Code: one GitHub repository, `zengzishuo/synVep`, last updated May 2021, no licence shown. That is a maintenance risk.

Other candidates I found by listing but could not verify for accuracy or licence: usDSM ([PMID 33866367](https://pubmed.ncbi.nlm.nih.gov/33866367/)), FDPSM ([PMID 40082068](https://pubmed.ncbi.nlm.nih.gov/40082068/)), epSMic ([PMID 38096097](https://pubmed.ncbi.nlm.nih.gov/38096097/)). SilVA, DDIG-SN, regSNP-splicing and SURF I could not locate working pages for at all; several may be dead.

**The practical answer for synonymous variants: lean on splicing, not on codon optimality.** Splicing disruption is the mechanism with the best tooling and the clearest evidence base. SpliceAI is the standard, and under research use it is available: models are CC BY-NC 4.0 "for academic and non-commercial use" and the precomputed annotations are "free for academic and not-for-profit use" ([repo](https://github.com/Illumina/SpliceAI)). Two practical notes: the code itself carries the PolyForm Strict License 1.0.0, which is a different and more restrictive grant than the models, and the repository was archived on 20 April 2026, so expect no further maintenance.

---

## 5. Catalytic site identification

You asked specifically that the tool know where catalytic sites are, from annotation or from alignment. Four routes, in descending reliability.

**Route 1 — UniProt feature annotation with evidence codes.** The `ACT_SITE` and `BINDING` features, CC BY 4.0, already in the record you are fetching. Critically, each carries an ECO code that tells you how it was established (section 10). An active site with `ECO:0000269` is experimental; one with `ECO:0000250` is inferred from a homologue; one with `ECO:0000256` was asserted automatically by a rule. **Treat these as three different facts.** Most tools flatten them into "active site: yes", which is where overconfidence enters.

**Route 2 — M-CSA, for enzymes, and this is the one nobody uses.** As of 2 December 2026 it holds 1,003 hand-curated entries, 734 with a detailed mechanistic description, spanning 895 EC numbers, and it extends those to 73,211 SwissProt sequences and 15,541 PDB structures that are homologous and "catalysing the same reaction with an identical active site". Licence CC BY 4.0. Access is a REST API, explicitly "the preferred way", with endpoints for residues, entries, and a >200 MB `homologues_residues.json` covering homologue-extended residues; the flat files are no longer updated. Filters include `entries.proteins.sequences.uniprot_ids` and EC codes ([M-CSA](https://www.ebi.ac.uk/thornton-srv/m-csa/), [download/API](https://www.ebi.ac.uk/thornton-srv/m-csa/download/)). A December 2025 addition, EnzyMM, does structure-motif search against a library of 6,870 templates from M-CSA.

Read those numbers carefully: **1,003 curated enzymes is small, but 73,211 mapped sequences is not.** For a well-characterised enzyme family you get curated catalytic residues *with a mechanism*, which is strictly more useful than a pathogenicity score, and no commercial product surfaces it. Coverage is the limit: outside those families you get nothing, and you fall through to routes 3 and 4.

**Route 3 — InterPro and PROSITE site patterns.** InterPro carries site-level entry types including active site, binding site, conserved site and PTM, so a domain hit can place a catalytic residue by pattern. I could not read InterPro's licence page — it 404s, and the site is JavaScript-rendered — so the licence is unconfirmed; EMBL-EBI's institutional policy is to move resources to CC0 or CC BY, with 68% on Terms-of-Use or CC0 and 22% on CC BY as of 2024 ([EBI licensing](https://www.ebi.ac.uk/licencing/)), which makes InterPro very likely usable, but **verify before shipping**. Downloads are at [InterPro download](https://www.ebi.ac.uk/interpro/download/). PROSITE is CC BY-NC-ND 4.0, with "Commercial users... asked to pay a yearly license fee", "irrespective of the method by which they access the database", administered through GeneBio ([PROSITE licence](https://prosite.expasy.org/prosite_license.html)). PROSITE patterns are the best source of active-site positions. *(Revision 2: under research use they are free — "No license fee is charged to academic users" — so use them, with the NoDerivatives caveat in 8.2 if you ever redistribute derived pattern files. Pfam/InterPro HMMs remain the substitute if the project's status changes.)*

**Route 4 — conservation from alignment, for a protein with no annotation at all.** This is the fallback you asked about, and it is weaker than people assume. Conservation finds *functionally important* residues, not catalytic ones; it cannot tell a catalytic aspartate from a structurally essential buried one, nor from a residue conserved because of a shared ancestral constraint. ConSurf is the standard implementation — outputs per-position normalised scores, grades 1–9, and an explicit reliability flag where the confidence interval spans four or more grades, with structural projection and PyMOL/ChimeraX scripts ([ConSurf](https://consurf.tau.ac.il/), [overview](https://consurf.tau.ac.il/overview/)). The only quantitative figures on its pages are simulation benchmarks of *rate recovery*, not functional-site recall: Rate4Site Spearman 0.831 at 16 sequences, 0.974 at 512 taxa, 0.597 on influenza neuraminidase with 134 sequences. Note what that last number implies — on a real alignment of moderate depth, rate estimation itself is only moderately accurate.

**ConSurf is academic-only:** "This ConSurf software ("Software") may be used only by Academic End Users solely for non-commercial research purposes", and no API is described on its pages. Compute conservation yourself regardless: pull homologues from UniRef90, align, and score with your own entropy or rate method. That is a day of work with MMseqs2. *(Revision 2: under research use ConSurf is available to an eligible individual — but note its definition of Academic End User excludes work "for or with commercial organizations of any kind", which is stricter than most, and it is still web-only with no API. So the recommendation is unchanged; it is now a matter of engineering rather than licensing.)*

**My recommendation for the enzyme case:** chain the routes and report which one fired. "Catalytic Asp, M-CSA entry 123, mechanism curated, your residue maps by homology at 61% identity" is a far stronger statement than "conserved residue, grade 9", and the user needs to know which they got.

---

## 6. Reverse design mode

You asked for four goal categories. They are not remotely equal in difficulty, and flattening them would be the worst mistake in the product.

### 6.1 Mimic a known disease mutation — tractable now, essentially a join

For a human protein this is a ClinVar/COSMIC lookup filtered to pathogenic assertions at or near a position of interest, ranked by review status and evidence. There is no modelling. Build it first; it is the cheapest win in the whole document.

The genuinely useful and slightly harder version is **cross-species transfer**: "this human disease mutation is R175H in TP53 — what is the equivalent position in my mouse or zebrafish construct?" That is an alignment problem with real failure modes (indels near the site, paralogue confusion, non-conserved residue identity) and it is exactly what a bench scientist building a model-organism mutant needs. I did not find a tool doing it cleanly. Worth building.

**Zoogle (Arcadia Science) answers the question that comes before it, and the two compose well.** Zoogle is an "Organism Selection Portal" that takes a human gene and predicts which organisms would best model it. Its stated method: 62 "experimentally tractable organisms across the eukaryotic tree of life", compared to human proteins by combining phylogenetic distance with protein biophysical properties — molecular weight, aromaticity, instability index, flexibility, GRAVY, isoelectric point, charge at pH 7, helix and sheet fraction, and molar extinction coefficient of cysteines — to find organisms whose proteins are "unexpectedly similar to humans". It runs both directions (human gene → organisms, and organism → human-relevant genes), offers a full dataset download, and reports surprising hits such as zebrafish, algae and paramecium scoring well despite phylogenetic distance. Methods and results were published 14 December 2024, with experimental follow-ups in *Chlamydomonas* and nematodes ([Zoogle](https://zoogle.arcadiascience.com/about)).

Chained with the alignment step above, that gives a workflow nobody currently offers end to end: **human disease mutation → Zoogle picks the organism → ortholog alignment transfers the position → this tool reports the equivalent mutation, whether the residue is actually conserved, and how to build it.** Zoogle picks the organism; your tool picks the residue and the codon. That is a clean division of labour rather than an overlap.

Three caveats, and the second is the one that matters for scope.

1. **Zoogle is eukaryote-only and anchored on human genes.** It does nothing for bacterial secretion systems, so it strengthens the human-adjacent and model-organism side of the tool, not the bacterial side.
2. **Its similarity metric is whole-protein biophysics plus phylogeny, not functional-site conservation.** It can tell you an organism's protein is unexpectedly human-like overall; it cannot tell you the catalytic aspartate or the phosphosite is conserved. Checking that is precisely what your tool adds, and it is a real check — a protein can score as globally similar while the residue you care about is substituted. **Do not present a Zoogle organism recommendation as implying the position transfers.** Verify the residue, every time.
3. **Licensing needs checking before you depend on it.** Arcadia's site Terms of Use grant only a "non-transferable, non-exclusive, revocable, limited license to use and access the Site solely for your own personal, noncommercial use", and restrict users from accessing the Site "in order to build a similar or competitive website, product, or service" or from downloading or redistributing site content "except as expressly stated" ([terms](https://www.arcadiascience.com/terms-of-use), last updated 4 December 2025). Those are website terms, and the terms themselves note that individual features may carry their own additional rules — the dataset download very likely does, since Arcadia is an open-science organisation and its publications are openly licensed. **So: use the published dataset under whatever licence it carries, do not scrape the web portal, and read the download's own terms first.** I did not verify the dataset licence, and that is the one thing to check before building on it. Your tool is not an organism-selection product, so the competitive-use clause should not bite, but that is my reading rather than a verified position.

### 6.2 Silence — tractable, mostly rules

"Silence" means abolish function, and for most proteins there is a short list of reliable ways: mutate an experimentally annotated catalytic residue (M-CSA or UniProt `ACT_SITE` with `ECO:0000269`), introduce a nonsense codon early, break an essential disulphide, or mutate a known-essential binding residue. These are rules over annotation, not predictions, and their confidence comes from the annotation's evidence code. A tool that returns "D156A — catalytic aspartate, M-CSA curated mechanism, 4 published mutagenesis reports at this position" is giving a scientist something they can act on with no prediction involved.

Caveat to state in the output: a catalytic-residue mutation silences catalysis, which is not the same as silencing every function of a multi-domain protein, and it may be dominant-negative rather than null.

### 6.3 Disrupt partially — tractable with caveats

Interface residues, allosteric sites, destabilising-but-folded mutations. Here you are ranking candidates by predicted ΔΔG or interface ΔΔG and filtering to those that disrupt without unfolding — a two-sided constraint ("destabilising enough to matter, not so much that it aggregates") that is genuinely useful and that no existing tool expresses. Accuracy inherits from the ddG predictors, so moderate. Present as a ranked shortlist for testing, never as an answer.

### 6.4 Enhance function — a research problem, and you should say so

There is no method that reliably proposes function-enhancing point mutations from sequence and structure. The predictors in section 3.1 score deviation from evolutionary expectation, which is the opposite signal. Directed evolution exists because this problem is unsolved.

What is honest and still valuable:

- **Retrieval.** Find reported activating or stabilising mutations in this protein and its homologues, from the literature and from MaveDB deep mutational scans. If someone has already measured it, say so.
- **Consensus/ancestral stabilisation.** Proposing the consensus residue at positions where the query deviates from its family is a well-established route to *stability* gains, and stability is not activity. Offer it, labelled as stability-only.
- **Explicit refusal.** For "make this enzyme faster", the tool should say it cannot, name what it can do instead, and point at the literature. A tool that refuses one question credibly is trusted on the other four.

Do not ship a ranked list of "enhancing" mutations derived from inverted pathogenicity scores. It would be the single thing most likely to destroy the tool's credibility with a reviewer who knows the field — and your intended users are exactly those people.

---

## 7. Where the language model belongs, and where it must not

This is the most important judgement in the document, so it gets stated as a rule with no hedging.

**The model may not produce any number that an established method produces.** No ΔΔG. No pathogenicity score. No conservation grade. No CAI value. No interface energy. No allele frequency. No melting temperature. If a deterministic tool or a database field can produce the value, the model's job is to call that tool, read the result, and cite it. A model-generated ΔΔG is indistinguishable in presentation from a computed one and completely different in reliability, and mixing them silently is how these products lose scientists' trust permanently.

**The model's real jobs, in order of how much value it adds:**

1. **Literature synthesis — but query the structured field first.** Find the papers that mutated this residue or nearby residues, in this protein or a homologue, and extract what was done and what happened. I overstated this on the first pass. UniProt's `MUTAGEN` features already carry curated site-directed mutagenesis outcomes for 28% of reviewed human and 22% of reviewed *E. coli* proteins (section 2.2), so where that annotation exists a database join beats a language model on both accuracy and cost. The model earns its place on the remaining majority, on the experimental context a one-line annotation omits, and on homologous positions that no annotation covers.

**Corrected again by the test in section 14, and this is the version to build.** I said "check the field, then fall through to the model". That is wrong, because coverage turns out to be idiosyncratic rather than proportional to how well studied a protein is — FUS has zero annotations, and all three bacterial secretion proteins I checked have zero. You cannot predict from the protein whether the field will be populated, so **always run the literature path, and treat `MUTAGEN` as a high-quality bonus when it happens to be there.** The field is a shortcut, not a gate.
2. **Reconciling conflicting evidence.** ClinVar says likely pathogenic with one submitter; gnomAD shows the allele at 0.3% in one population; AlphaMissense says 0.8; FoldX says +0.4 kcal/mol on a pLDDT-55 region. A scientist resolves that by reasoning about which source is trustworthy here, and so should the tool — in prose, with the reasoning shown.
3. **Mapping free text to structured claims.** Turning "the D156A mutant showed no detectable activity" in a 2003 paper into a structured, citable assertion attached to a position. Extraction is a language task; it is also the step where hallucination is most costly, so every extracted claim needs the quoted sentence and the PMID beside it.
4. **Normalising user input.** Accepting "the catalytic Asp in PDB 4XYZ chain B" or "D156A" or "c.467A>C" and resolving it to a UniProt accession and position. Unglamorous, high-value.
5. **Explaining the call, and declining it.** Writing the paragraph a scientist reads, and saying when the evidence does not support a conclusion.
6. **Designing the experiment.** Suggesting the right controls, the assay, the second mutation that distinguishes two mechanisms. This is where your bench experience is encodable and where no database can compete.

**The architecture that follows:** deterministic tools compute, the model orchestrates and narrates, and every number in the output carries the name of the tool that produced it and a link. The model's prose sits in a clearly separate block from the computed table. If you find yourself wanting the model to fill a gap in the table, leave the cell empty instead.

**One more constraint, and research use does not lift it:** COSMIC's terms forbid using its data to train AI models without written consent (clause 4.6, [COSMIC terms](https://www.cosmickb.org/terms/)), and that clause sits in a section with no academic carve-out, so it binds every licensee. Retrieval-augmented use at inference time is a different act from training, but the terms do not spell the distinction out. Since 8.2 excludes COSMIC on eligibility grounds anyway, this is moot for now — but the general rule it implies is not, and it is in the 8.3 footnote: restricted sources live on the retrieval side and never in a training set.

*(Revision 2: Claude Science enforces part of this boundary for you. Its reviewer agent flags "untraceable numbers" as a failure mode, which is the same rule as "the model may not produce a number a tool should have produced", arrived at independently. That is a reason to let the host do the narration rather than writing your own — see 9.2.)*

---

## 8. Data sources

### 8.0 The reframe: "research use only" is not one question but three

The first draft of this section assumed a commercial product. That was wrong, and correcting it is not a simple matter of striking out the non-commercial restrictions, because **research-use-only and non-commercial are different axes** and these licences turn on the second one.

Three readings are in play, and they give different answers:

| Reading | What it means | Effect on these licences |
|---|---|---|
| **(a) RUO in the reagent sense** | Not for clinical, diagnostic or therapeutic use | Says nothing at all about academic versus commercial. On its own it clears almost nothing here |
| **(b) Academic or personal non-commercial** | You are at a non-profit, or doing this personally and not for any for-profit entity | Clears most restrictions. This is the reading the rest of section 8 assumes |
| **(c) Internal research at a for-profit company** | Unsold, unproductised, purely internal R&D at a company | Several licences call this **commercial anyway**, with no product condition |

Reading (c) is the trap, and it is not hypothetical given that you co-founded a company. Two licences are explicit:

- **COSMIC** defines Commercial Use as "use by a company or organisation whose primary purpose is to make money, otherwise known as a 'for-profit' company or organisation" — no sale or product condition — and its examples list "Use of the COSMIC data ... in research and development within a commercial (for-profit) setting" as needing a commercial licence. Academic Use is confined to organisations whose "primary purpose is to serve a charitable, educational, scientific or literary purpose" ([terms](https://www.cosmickb.org/terms/), [licensing](https://www.cosmickb.org/licensing/)).
- **Rosetta** defines a Non-Commercial User as either an employee of a not-for-profit institution, government lab or university, or an individual — with the individual prong "excluding (a) any use by, for, or on behalf of an entity organized for profit; (b) any use intended for or directed toward commercial advantage or monetary compensation" ([LICENSE.md](https://github.com/RosettaCommons/rosetta/blob/main/LICENSE.md)).
- **ConSurf** is stricter still: an Academic End User is "an individual scientist who will not use the Software within the framework of his/her work for or with commercial organizations of any kind" ([terms](https://consurf.tau.ac.il/terms/)).

**This was the most consequential open decision in the document, and it is now settled: purely personal use, open source.** That puts you in reading (b) — a non-commercial individual under Rosetta's prong 2 and ConSurf's clause (i) — so group 1 and group 2 of 8.2 are available, with one exception. **FoldX is the exception**, because its grant runs to "Academic and Non-Profit Research **Institutions**" rather than to individuals; an unaffiliated researcher does not clearly qualify, which is a further reason ThermoMPNN stays the default in section 3.3. If you want FoldX, that is a question for CRG, not a reading of the page.

One residual point worth being deliberate about rather than ignoring: ConSurf excludes use "within the framework of his/her work for or with commercial organizations of any kind", which is broader than employment. A personal side project unconnected to your company sits outside that framework on a plain reading, but since you do not need ConSurf — compute conservation in-house, per section 5 — the cleanest answer is to not depend on it and avoid the question entirely.

**Open-sourcing adds a second obligation that personal use alone would not.** If you publish the code, people with different eligibility will run it, and the licences follow the data rather than the code. Three consequences, all cheap to handle at the start and awkward to retrofit:

- **Licence the code permissively, and do not let that imply anything about the data.** An MIT repository that silently downloads CC BY-NC data puts a commercial user in breach without telling them. Ship a `NOTICE` file listing each source, its licence, and its eligibility condition.
- **Make every restricted source an explicit opt-in**, off by default, that prints its licence terms the first time it is enabled. CADD, REVEL, PolyPhen-2, SpliceAI, PROSITE and dbNSFP 'a' all belong behind such a flag. The open sources — UniProt, PDB, AlphaFold, IntAct, BioGRID, STRING, M-CSA, ThermoMPNN — are the default path, and the tool should be fully useful with nothing but those.
- **Vendor nothing but ELM.** See 8.3. For an open-source repository this stops being a preference and becomes the rule, because a public repository is redistribution.

A second, independent axis matters if you open-source it: **bundling versus fetching.** Using non-commercial data locally and redistributing it in a public repository are different acts. ELM permits non-commercial redistribution; PROSITE is labelled NoDerivatives; COSMIC bars redistribution outright in several clauses. The design rule that falls out of this is in 8.3.

### 8.1 Open for any use, commercial included — build on these regardless

| Resource | Licence (verified) | Access | Cadence | Notes |
|---|---|---|---|---|
| **UniProt** | CC BY 4.0, "to all copyrightable parts of our databases" ([licence](https://www.uniprot.org/help/license)) | REST, `rest.uniprot.org`; EBI Proteins API at `www.ebi.ac.uk/proteins/api`, **200 requests/second/user** ([Proteins API](https://www.ebi.ac.uk/proteins/api/doc/)) | ~8-weekly releases | The spine of the whole tool: sequence, features, active/binding sites, PTMs, evidence codes, cross-refs |
| **gnomAD** | Primary data **CC0** ([policies](https://gnomad.broadinstitute.org/policies)) | Browser, API, bulk on GCP/AWS | Per release (v4.1 current) | "no restrictions or embargoes". **But see 8.3 on SpliceAI** |
| **ClinVar** | US government, no licence fee; attribution requested ([use](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/)) | FTP XML/VCF at `ftp.ncbi.nlm.nih.gov/pub/clinvar/`, E-utilities | **Weekly, Mondays**; first-Thursday release archived monthly | Review status is the field that matters, not the assertion |
| **PDB (RCSB)** | **CC0 1.0** for archive data, and "All data provided by RCSB PDB programmatic APIs are available under the same license" ([usage policy](https://www.rcsb.org/pages/usage-policy)) | Web APIs, downloads | Weekly | Software MIT/Apache 2.0 |
| **AlphaFold DB** | **CC BY 4.0**, "available for academic and commercial use" ([download](https://alphafold.ebi.ac.uk/download)) | REST; per-species archives; FTP `ftp.ebi.ac.uk/pub/databases/alphafold` | Not stated | Keyed on UniProt accession. Proteins >2700 aa are stored as 1400 aa fragments — handle this |
| **IntAct** | Data **CC BY 4.0**, software Apache 2.0 ([licence](https://www.ebi.ac.uk/intact/about#license_privacy)) | REST, PSI-MI XML, MI-JSON, MITAB | Not stated | IMEx-curated, evidence-level detail |
| **BioGRID** | **MIT** — "100% freely available to both academic and commercial users" ([downloads](https://downloads.thebiogrid.org/BioGRID)) | Bulk by organism; LATEST filenames for scripting | Apparently monthly (BIOGRID-5.0.264) | The most permissive interaction source |
| **STRING** | **CC BY 4.0**; access page explicitly permits "AI applications, including RAG, MCP servers and model training" ([access](https://string-db.org/cgi/access)) | REST, bulk download | v12.5 since 29 Sep 2026; major versions 2–3 yearly | Scores are *predicted* associations — do not present as experimental |
| **M-CSA** | **CC BY 4.0** ([about](https://www.ebi.ac.uk/thornton-srv/m-csa/about/)) | REST API preferred; flat files frozen | Not stated | 1,003 curated, 73,211 homologous SwissProt sequences |
| **SKEMPI 2.0** | CC BY 4.0 badge ([site](https://life.bsc.es/pid/skempi2/)) | Download | Static | 7,085 interface mutations with measured ΔΔG |
| **AlphaMissense predictions** | **CC BY 4.0** (code Apache-2.0) ([repo](https://github.com/google-deepmind/alphamissense)) | Precomputed only — **weights are not released** | Static (2023) | Human missense only. Cannot score a novel or non-human protein |
| **ThermoMPNN** | MIT ([repo](https://github.com/Kuhlman-Lab/ThermoMPNN)) | Local inference, weights in repo | — | The ddG route with no eligibility test and no licence to renegotiate later |
| **ProteinMPNN** | MIT ([repo](https://github.com/dauparas/ProteinMPNN)) | Local | — | Useful for the consensus/stabilisation design route |
| **ProtVar** | CC BY 4.0 "except where otherwise noted" ([about](https://www.ebi.ac.uk/ProtVar/about)) | REST API 2.0, MCP server | UI/API/data versioned separately | Treat as an upstream dependency for human variants |
| **CoCoPUTs** | **Not stated** — likely US public domain, needs confirming ([site](https://dnahive.fda.gov/dna.cgi?cmd=cuts_main)) | Download tab; no account | "regularly updated", no version given | Codon, codon-pair, dinucleotide; tissue, cancer, cell-line tables |

### 8.2 What research use opens up, and what it does not

Three groups. I re-read each licence under reading (b) rather than assuming research use clears it.

**Group 1 — opens up cleanly. These were the losses that hurt, and they are back.**

| Resource | Verbatim basis | What it unlocks |
|---|---|---|
| **CADD** | "CADD scores are freely available for all non-commercial applications" ([site](https://cadd.gs.washington.edu/)) | Precomputed scores for ~9bn SNVs; v1.7 adds ESM-1v features |
| **REVEL** | "REVEL scores are freely available for non-commercial use" ([downloads](https://sites.google.com/site/revelgenomics/downloads)) | Precomputed ensemble scores, all human missense |
| **PolyPhen-2** | "free for academic instruction and research use only" ([downloads](http://genetics.bwh.harvard.edu/wiki/!pph2/downloads)) | Standalone source plus databases |
| **dbNSFP, 'a' branch** | "dbNSFP4.9a suitable for academic use, which includes all the resources" ([page](https://sites.google.com/site/jpopgen/dbNSFP)) | **The big one.** All 46 predictors in one tabix file, including PolyPhen2, VEST, REVEL, ClinPred, CADD, LINSIGHT, GenoCanyon, MutScore — the eight the commercial branch strips |
| **SpliceAI** | Models "provided under the CC BY NC 4.0 license for academic and non-commercial use"; precomputed annotations "free for academic and not-for-profit use" ([repo](https://github.com/Illumina/SpliceAI)) | **Unlocks the synonymous-variant axis I deferred in section 12.** Note the code itself is PolyForm Strict License 1.0.0, and the repo was archived 20 April 2026 |
| **ELM** | "ELM data can be downloaded & distributed for non-commercial use" — site footer, which I read directly | **Unlocks the PTM/motif axis I deferred.** Note it permits *distribution*, so you may bundle it if the tool stays non-commercial |
| **PROSITE** | "No license fee is charged to academic users, nor is any restriction imposed on their non-commercial use or reuse of the data" ([licence](https://prosite.expasy.org/prosite_license.html)) | Active-site patterns, better than Pfam HMMs alone for section 5 route 3. **But see the caveat below** |

**Group 2 — opens up, but only if you are an eligible person, and eligibility is defined narrowly.** These are the ones reading (c) would cost you.

| Resource | Who exactly qualifies | Note |
|---|---|---|
| **Rosetta** | Employees of not-for-profit institutions, government labs, universities; **or** individuals, "excluding (a) any use by, for, or on behalf of an entity organized for profit" ([LICENSE.md](https://github.com/RosettaCommons/rosetta/blob/main/LICENSE.md)) | Also: "All forks of the Rosetta code must maintain the current licensing restrictions." PyRosetta, RFdiffusion and RosettaDL have separate terms |
| **ConSurf** | "an individual scientist who will not use the Software within the framework of his/her work for or with commercial organizations of any kind" ([terms](https://consurf.tau.ac.il/terms/)) | "for or **with**" is broader than employment. Still web-only with no API, so compute conservation in-house anyway — now by choice, not by licence |
| **FoldX** | "freely available to Academic and Non-Profit Research Institutions for research purposes only" ([licensing](https://foldxsuite.crg.eu/licensing-and-services)) | **Institutional, not individual.** Needs an Academic License Agreement plus registration; I could not read the agreement text, so redistribution and pipeline-embedding terms are unverified. An unaffiliated individual does not clearly qualify |

**Group 3 — stays closed regardless. Research use does not help.**

| Resource | Why research use does not clear it |
|---|---|
| **PhosphoSitePlus** | The download bar is **not commercial-only**. The clause withholds any right "(ii) to download any Data or other content from the Site" with no qualifier, and says access "to download the Data are not permitted, unless agreed to by CST in a separate written agreement" ([terms](https://www.phosphosite.org/psp/legal/terms-and-conditions), which I read directly). A separate search found no academic data-download route on any readable CST or PSP page. You may use the website as a researcher; you may not pull the data into a tool. **Substitute: UniProt `MOD_RES`, plus ELM for motifs now that ELM is available.** |
| **COSMIC** | Two independent blocks. First, eligibility: Academic Use requires an organisation whose primary purpose is charitable, educational or scientific, so reading (c) fails outright, and the terms do not address an unaffiliated individual at all. Second, and regardless of eligibility, **clause 4.6 applies to every licensee**: "Licensee must not use data from COSMIC to train any Artificial Intelligence models without express written consent". Clause 4 is headed "Registered User Acknowledgements and Agreements" with no academic carve-out. Redistribution is separately barred — clause 2.1.2, clause 4.7, and Part C(g): "COSMIC data may never be packaged or distributed further to a customer". **Substitute: ClinVar for germline, cBioPortal/TCGA open data for somatic.** |
| **Europe PMC bulk text** | The restriction is copyright, not commerce, so research use is irrelevant to it. See 8.3 |
| **mCSM-PPI2** | A technical barrier, not a licence one: web server only, no API ([site](https://biosig.lab.uq.edu.au/mcsm_ppi2/)) |

**One unresolved conflict, flagged rather than resolved.** PROSITE's page says there is "no restriction imposed on their non-commercial use or reuse of the data" for academic users, while labelling the data CC BY-NC-**ND** 4.0, which forbids derivatives. The page never mentions derivatives or redistribution by academic users. Those two statements cannot both be read at full strength. For local use it does not matter; if you intend to ship PROSITE-derived pattern files in a public repository, ask SIB before you do. This is my reading of a genuine ambiguity in their text, not a verified position.

### 8.3 Traps that survive the reframe

**gnomAD is CC0 but its annotations are not all CC0 — and this one now works in your favour.** Its policy page: "Some annotations may have restrictions on usage. For instance, SpliceAI annotations have been computed by Illumina and are provided with permission under a CC BY NC 4.0 license for academic and non-commercial use". Under a commercial reading that closed the splicing route, and with it the synonymous-variant axis (section 4.4). Under research use it is open. Keep the provenance note in your code anyway, because it is the kind of thing that silently becomes a problem if the project's status ever changes.

**dbNSFP's academic branch is the single highest-leverage dependency in the stack, and you can now use it.** Its page: "dbNSFP4.9a suitable for academic use, which includes all the resources, and dbNSFP4.9c suitable for commercial use, which does not include Polyphen2, VEST, REVEL, ClinPred, CADD, LINSIGHT, GenoCanyon, MutScore". One tabix-indexed file replaces eight separate integrations plus their eight separate licence negotiations. Two cautions remain. The page warns "dbNSFP does not grant the non-academic usage of those scores/contents, so please contact the original score/content providers for that purpose" — so the branch is a convenience, not a licence grant, and the component terms still bind you. And there is an internal inconsistency about which branch carries AlphaMissense across versions 4.5 to 4.9; resolve it against the current release at [dbnsfp.org](https://www.dbnsfp.org/), since the page I read is marked as covering legacy versions only.

**Bundle nothing you did not have to.** The design rule that falls out of 8.0's second axis: **fetch at runtime under the user's own registration rather than vendoring data into the repository.** COSMIC bars redistribution outright; PROSITE's ND label is unresolved; FoldX's agreement terms on embedding are unverified. ELM is the exception that proves the rule — it explicitly permits non-commercial distribution, so it is the one you may safely bundle. Fetching also makes the tool honest about staleness and keeps the licence burden with the user who accepted the terms, which is the right place for it. This costs you nothing in an RUO tool and it is the difference between a reversible decision and an irreversible one.

**Europe PMC permits text mining only through its own services, and only on a subset.** Its copyright page: "Crawlers and other automated processes may NOT be used to systematically retrieve batches of articles... Bulk downloading of articles from the main Europe PMC site, in any way, is prohibited because of copyright restrictions", and the OAI, RESTful, SOAP and bulk download services "are the only services that may be used for automated downloading", limited to the open access subset, where "The license terms are not identical for all the articles" ([copyright](https://europepmc.org/Copyright)). The REST service covers "over 33 million publications", "10.2 million full text articles and 6.5 million open access articles", with an Annotations API for text-mined genes, proteins, diseases and accessions ([REST service](https://europepmc.org/RestfulWebService)). No numeric rate limit is stated on the page I read.

So: your literature layer reads abstracts for everything and full text only for the open-access subset, per-article licence permitting. Mastermind's 11.2M indexed full-text articles exist because Genomenon pays for that access. You will not match it, and you should not pretend to — scope your literature claim to "open-access full text plus all abstracts", stated plainly.

**Footnote: keeping commercialisation reversible.** If this ever stops being research-use-only, the cost is bounded and knowable, provided you follow the fetch-don't-bundle rule above. You would lose the whole of 8.2 group 1 except ELM's data under a renegotiated licence, which in practice means swapping dbNSFP 'a' for 'c' (losing eight predictors), dropping SpliceAI and the synonymous axis, dropping PROSITE patterns in favour of Pfam HMMs, and replacing Rosetta or FoldX with ThermoMPNN — which is why section 3.3 still recommends ThermoMPNN as the default even now that FoldX is available. Nothing in group 3 changes, because it is already excluded. The one genuinely irreversible mistake would be training or fine-tuning a model on restricted data, since you cannot un-train it: COSMIC's clause 4.6 is the explicit case, and SpliceAI's CC BY-NC models are the quiet one. **Keep every restricted source on the retrieval side and never in a training set, and the commercial door stays open.** That is a one-line architectural commitment, and it is the only thing you need to decide now.

### 8.4 Identifier mapping — the part that will eat your time

Nothing here shares an identifier space, and every mapping is lossy.

- **Genome to protein.** ClinVar, dbSNP and gnomAD are genomic (chromosome, position, ref, alt, on GRCh37 or GRCh38). UniProt, PDB and AlphaFold are protein. The mapping runs through a transcript, and the answer depends on which transcript you pick. ProtVar's 169M precomputed mappings exist because this is hard; its own notes say the core mapping is on UniProt 2025_01 with a remap to 2026_01 "under way", so even they lag.
- **Isoforms.** A position means nothing without the isoform. UniProt canonical is not always the clinically used transcript, and MANE Select is the emerging answer for human. Non-human has no equivalent. **For human, ProtVar's `/mapping` endpoint already does this correctly** — I verified it returns every isoform with its own position for TP53 R175H (section 2.2), so call it rather than reimplementing it. For non-human you are on your own, and this bullet is the work.
- **PDB to UniProt numbering.** PDB author numbering, PDB label numbering and UniProt numbering routinely disagree, by construct tags, cloning artefacts and disordered gaps. SIFTS is the authoritative mapping and you must use it rather than assuming an offset. You have already been bitten by this if you have deposited six structures.
- **Gene symbols are not identifiers.** They get renamed, they are ambiguous across species, and aliases collide. Resolve to UniProt accession immediately and keep the symbol only for display.
- **PTM and motif coordinates** are given against whichever sequence version the source used. An off-by-a-few error here silently moves a phosphosite.
- **AlphaFold fragments.** Proteins over 2700 residues are fragmented at 1400 aa in the bulk archives, so residue *n* is not at index *n*.
- **COSMIC** uses its own COSV/COSM identifiers, adding another mapping layer, for data you probably cannot use commercially anyway.

**Design consequence:** make the internal canonical key `(UniProt accession, isoform, residue position, sequence checksum)`, store the source's original identifier alongside every imported fact, and refuse to merge two facts whose sequences do not match at the position in question. The checksum check is cheap and it will catch the class of bug that silently corrupts this kind of tool.

---

## 9. Architecture

### 9.1 The pipeline

A single pass, with the model as orchestrator and narrator only:

1. **Resolve** the user's input to `(accession, isoform, position, wild-type residue, mutant residue)` and verify the wild-type residue matches the sequence. Fail loudly if it does not — a mismatch usually means an isoform or numbering error, and it is the most common user mistake.
2. **Fetch** in parallel: UniProt record and features; AlphaFold model plus pLDDT/PAE, or a PDB structure plus SIFTS mapping; ClinVar and gnomAD if human; IntAct/BioGRID/STRING partners; M-CSA if it is an enzyme; InterPro domains; ProtVar if human.
3. **Compute** what is not precomputed: conservation from a UniRef90 alignment; ESM2-650M log-odds; ThermoMPNN ΔΔG with the local pLDDT attached; burial and contacts from the structure; Missense3D-style structural checks; codon options and primer properties for the target host.
4. **Retrieve** literature: Europe PMC search on protein, gene, position and mutation notation, including the common formats (D156A, Asp156Ala, p.Asp156Ala), plus homologue positions.
5. **Reason**: the model reconciles the evidence per axis, writes the narrative, and assigns the confidence described in section 10.
6. **Report**: a computed table with provenance on every cell, then the narrative, then the construct plan, then an explicit list of what could not be determined.

Steps 1 to 4 are deterministic and cacheable. Step 5 is the only model call that matters. Keep that boundary visible in the code, because it is the boundary users will ask about.

### 9.2 Claude Science as the delivery vehicle, not a standalone app

Anthropic shipped **Claude Science** on 30 June 2026, in beta on macOS and Linux for Pro, Max, Team and Enterprise plans ([announcement](https://www.anthropic.com/news/claude-science-ai-workbench), [claude.com/science](https://claude.com/science)). It is described as "an app that integrates the tools and packages that researchers most commonly use, produces auditable artifacts, and provides flexible access to computing resources", and it runs "locally on macOS or Linux, or on a remote machine over SSH or with an HPC login node".

Read against section 9.1, it supplies most of the scaffolding and leaves you the part that is actually yours:

| What section 9.1 needs | Claude Science already provides |
|---|---|
| Database fetch layer (step 2) | A coordinating agent with "over 60 curated skills and connectors pre-configured for genomics, single-cell, proteomics, structural biology, cheminformatics", backed by "more than 60 scientific databases" and naming UniProt, PDB, Ensembl, Reactome, ClinVar, ChEMBL and GEO explicitly |
| Literature retrieval (step 4) | Journals and preprint servers are connected; Claude for Life Sciences added PubMed, bioRxiv and medRxiv connectors |
| Compute for ESM2, ThermoMPNN, alignments (step 3) | Builds environments and manages jobs on "your own HPC cluster over SSH, or your Modal account", scaling "from a single GPU to hundreds" |
| Structure prediction where none exists | NVIDIA BioNeMo Agent Toolkit skills, including "Evo 2, Boltz-2, and OpenFold3" |
| Narrative and reasoning (step 5) | The generalist coordinating agent, which "can spin up others and engage with specialist agents created by users" |
| Report, provenance, declining (step 6) | Figures ship with "the exact code and environment that produced it, a plain-language description of how it was created, and the full message history". A **reviewer agent** "inspects the outputs, flagging incorrect citations, untraceable numbers, and figures that don't match their underlying code, and self-correcting as it goes" |
| 3D structure display | Renders "3D protein structures, genome browser tracks, chemical structures" natively |

Two things follow, and the second is the more important.

**First, the integration path is a skill, and it already exists as a documented mechanism.** Claude Science "can connect to these as well, saving any pipeline as a reusable skill or accessing your lab's preferred tool using a connector, with future sessions inheriting them automatically". You write Agent Skills and MCP servers in Claude Code every day, so this is a format you already know. The build becomes: a skill that owns the mutation-specific reasoning — identifier and isoform resolution, M-CSA catalytic mechanism lookup, UniProt `MUTAGEN` retrieval, the evidence tiering of section 10, codon and primer design, and the reverse-design rules of section 6 — delegating fetch, compute, narrative and rendering to the host.

**Second, the reviewer agent is independent confirmation of section 10's design, and there is a worked precedent.** My confidence model argues for separating computation from narration and for refusing to let the model emit numbers it should have looked up. Claude Science's reviewer agent flags "untraceable numbers" as a first-class failure mode, which is the same judgement reached independently. The announcement also describes Jérôme Lecoq at the Allen Institute building "a multi-agent 'computational review template' comprising about 20 custom skills", using "actor-critic pairs: one agent creates content while a separate reviewer agent evaluates it for accuracy and citation fidelity", with claims and quantitative findings stored in "an evidence state database". That is close enough to sections 7 and 10 to be worth reading as a template rather than reinventing: the evidence-state database is my per-axis evidence table, and the actor-critic pair is my compute/narrate boundary.

**Caveats, stated rather than glossed.** It is beta, so the skill and connector interfaces may move under you. It requires a paid Claude plan, and Team and Enterprise users need an admin to enable it — a dependency a standalone CLI would not have, and a real consideration if you want a bench scientist with no Claude subscription to run your tool. Building on it also couples your tool's reach to its adoption. The honest hedge is to keep the deterministic core (9.1 steps 1 to 4) as a plain Python package with no Claude dependency, and make the skill a thin wrapper over it. That way the library stands alone, the skill is the distribution, and neither decision traps you. I would do it in that order.

One practical note with a closed door: Anthropic offered up to 50 **AI for Science** projects with up to $30,000 in credits and up to $2,000 of Modal compute, but applications closed on 15 July 2026 and those projects ran to 1 December 2026 — which is to say, yesterday. If a second round opens, this project is a natural fit, and there is an [AI for Science Discourse community](https://www.anthropic.com/news/claude-science-ai-workbench) where that would be announced. There is also a Team plan with "discounted seats for active scientific labs at academic institutions and nonprofit research organizations", which interacts with the eligibility question in 8.0 — if you take an academic Team plan, make sure the affiliation you claim there is the same one you rely on for Rosetta and FoldX.

---

## 10. Confidence scoring

### 10.1 Do not produce one number

A single 0–1 score that blends a three-star ClinVar assertion, a FoldX ΔΔG on a pLDDT-55 loop, one 1998 paper and a model's inference is not meaningful, and a scientist will not trust it once they see what went into it. Two design decisions follow.

**Report confidence per axis, not per mutation.** The tool can be highly confident that a residue is a curated catalytic aspartate and have no view at all on its interaction effects. Collapsing those loses the information the user needs.

**Grade evidence by kind before weighing it.** Use the evidence codes that already exist rather than inventing a scale. UniProt attaches ECO codes to every annotation, and they map directly onto the tiers you need ([UniProt evidence](https://www.uniprot.org/help/evidences)):

| Tier | Example evidence | What it means |
|---|---|---|
| A — measured | `ECO:0000269` (experimental, with PubMed); a MaveDB DMS value at this exact position; ClinVar with multiple submitters and no conflict | Someone measured this |
| B — strong inference | `ECO:0007744` (manual, PDB-based); `ECO:0000250` (by similarity, from a named homologue); interface from a solved complex | Inference from experimental data on a related object |
| C — computed | ΔΔG, AlphaMissense, ESM, conservation, pocket prediction | A method's output, with the method's known error |
| D — automatic annotation | `ECO:0000255`, `ECO:0000256`, `ECO:0000313` (rule-based or imported) | Nobody looked at this |
| E — model inference | The language model's own reading | Lowest. Must be labelled, never a number |

A conclusion's confidence is set by its **best** supporting tier and reduced by conflict within that tier. Tier C evidence cannot raise a conclusion above "predicted", however many tier C sources agree, because they are correlated — AlphaMissense, ESM, CADD and conservation all read the same evolutionary signal, so four of them agreeing is nearly one source agreeing with itself. **That correlation is the main reason naive score-averaging overstates confidence**, and it is why ProtVar marks its own Score Radar "experimental".

### 10.2 Modifiers that must be applied

- **Structure quality.** A ΔΔG on a region with pLDDT < 70 drops a tier; below 50, report the number only with an explicit warning, or suppress it.
- **Annotation transfer distance.** A catalytic residue inherited from a 35%-identity homologue is weaker than one at 80%. Report the identity.
- **Population frequency as a veto.** A variant at appreciable frequency in a gnomAD population is probably not severely damaging, whatever the predictors say. This should be able to override tier C agreement.
- **Literature age and replication.** One 1997 paper is weaker than three independent reports; a single unreplicated claim should say so.
- **Position-level versus protein-level evidence.** "This protein is essential" says little about residue 156. Keep the distinction.

### 10.3 When to decline

The tool should refuse to call an axis when: no structure exists and no interface is annotated (interaction axis); no PTM is annotated within the motif window (PTM axis); the protein has no annotated active site and no M-CSA homologue and the request is about catalysis; the mutation is synonymous and no splicing predictor is licensed for the deployment; or evidence conflicts across tier A sources.

"No determination: no structural model above pLDDT 70 covers this residue" is a better output than a number. Build the declining path first, not last; it is what makes the rest credible.

---

## 11. What is hard, and what is not currently possible

Stated plainly, so you do not find these after building.

**Not possible today:**

- **Predicting function-enhancing mutations.** No reliable method. Section 6.4.
- **Distinguishing loss of function from gain of function from a score.** The predictors measure evolutionary deviation, which is sign-blind.
- **Predicting absolute expression level from codon usage.** CAI and tAI are relative, reference-set-dependent measures with no validated absolute accuracy.
- **Interface ΔΔG without a complex structure.** Predicting the complex first compounds errors in a way nobody has characterised well.
- **Allosteric effects of a distant mutation.** Essentially open.
- **Co-translational folding effects of a synonymous change.** Documented to be real (MDR1), not predictable.
- **Full-text literature mining at commercial scale.** Licensing, not technology. Section 8.3.

**Hard but doable, with real effort:**

- Identifier and isoform mapping done correctly (section 8.4). This is the most underestimated line in the project.
- Extracting mutation–phenotype claims from papers accurately enough to cite. Mutation notation is wildly inconsistent, and much of the good data is in figures, tables and supplements.
- Calibrating confidence so the numbers mean something. Requires a held-out set you trust; ProteinGym and MaveDB are the obvious sources.
- Cross-species position transfer with honest error reporting.
- Non-human coverage generally: no ClinVar, no gnomAD, sparser UniProt annotation, fewer structures. The gap you can fill is also the gap where the data is thinnest. **This is the central tension in the project and you should decide about it deliberately rather than discovering it.**

**Easy and undervalued:**

- Construct and primer design for the chosen mutation (section 4.1). Deterministic, immediately useful, nobody does it alongside the prediction.
- Pulling together UniProt features, structure, partners and ClinVar into one readable page. Unglamorous, and the reason people would open the tool daily.
- M-CSA integration. One API, high-value, nobody uses it.
- Saying clearly what is not known.

---

## 12. The MVP

**Target user and moment:** a bench scientist who has decided to make a point mutant and wants to know, before ordering primers, whether it will do what they intend and how to build it. Not a clinical variant interpreter — that job is well served already, by tools with clinical validation and curation effort you would not replicate, and for a research tool it is the less interesting question anyway.

**Recut in revision 2**, for two reasons: research use restored the licensed data I had cut, and Claude Science removed most of the scaffolding I had costed. The scope below is wider in capability and smaller in build than the first version.

### In scope

1. **Input**: UniProt accession (any organism) plus a mutation, in any common notation. Wild-type residue verified against the sequence.
2. **One-protein context page**: UniProt features with evidence codes shown rather than flattened — including `MUTAGEN`, the prior site-directed mutagenesis results, and `ACT_SITE`/`BINDING` **with the ChEBI ligand identity preserved**, which ProtVar drops. Two `MUTAGEN` requirements from the test in section 14, both of which produce wrong answers if skipped: carry the conditional qualifier verbatim (a description ending "when associated with A-84" is a *double*-mutant phenotype), and represent multi-residue and under-specified entries (`LIVLGL106DIDLGD`, `?103?`) rather than compressing them into a single substitution; InterPro domains; AlphaFold model with pLDDT at the position, or PDB with SIFTS mapping; interaction partners from IntAct and BioGRID; ClinVar and gnomAD if human; M-CSA catalytic residues and mechanism if the protein maps to an entry.
3. **Four computed signals, each with provenance**: conservation from your own UniRef90 alignment; ESM2-650M log-odds; ThermoMPNN ΔΔG with local pLDDT attached; a structural-context classification (buried/exposed, contacts, proline/glycine/cysteine special cases) in the Missense3D idiom. Bound or flag implausible ΔΔG magnitudes instead of printing them — ProtVar returns 23.8 kcal/mol for TP53 R175Y with no warning (section 2.2), and not repeating that is close to free.
4. **Literature retrieval**: Europe PMC search across mutation notation variants for this protein and its close homologues, returning the specific sentence and the PMID. Retrieval and quotation, no synthesis-as-fact.
5. **Narrative and per-axis confidence** by the tier scheme in section 10, with explicit declining.
6. **Construct plan**: recommended codon for the target host from CoCoPUTs, mutagenesis primers with Tm and GC, restriction sites created or destroyed, and a suggested silent screening site.
7. **Reverse mode, one goal only — "silence"**: rank candidate mutations from annotated catalytic and essential binding residues, plus early nonsense options, with the evidence code for each. This is rules over annotation, so it works on day one.
8. **PTM and motif axis — newly in scope, because ELM is now available.** Is the residue an annotated `MOD_RES` site; does the mutation fall inside an ELM-annotated motif; does it create or destroy a candidate motif match. Labelled as motif annotation, not prediction. This was deferred in revision 1 purely because ELM is non-commercial.
9. **Human pathogenicity panel via one dependency — newly cheap.** Pull dbNSFP's 'a' branch and you get CADD, REVEL, PolyPhen-2, SIFT, VEST, ClinPred, MutScore and the rest from a single tabix query, for human positions. One integration, not eight, and it makes the per-axis correlation warning in section 10.1 concrete, since you can now show the user how correlated these scores actually are.
10. **Output and form**: the deterministic core as a plain Python package with no Claude dependency, plus a **Claude Science skill** as the distribution (section 9.2). A thin CLI over the same core, for use without a Claude plan.

### Deferred, with reasons

- **"Enhance function"** — not solvable; shipping it would damage credibility (6.4). Unchanged by the reframe: this is a science limit, not a licence one.
- **"Mimic a disease mutation", and with it the Zoogle organism-selection chain** — tractable and cheap, but the lookup half is human-clinical and the least differentiated part. Add it second, together with cross-species position transfer and Zoogle (section 6.1), which is where the novelty is. Deferring it also buys time to check the Zoogle dataset licence.
- **Interface ΔΔG** — needs complex structures; add once the single-chain path is solid. Claude Science's Boltz-2 and OpenFold3 skills make predicting the complex easier than it was, which moves this closer, but section 3.4's warning about stacking a prediction on a prediction still holds.
- **Synonymous variant prediction (codon "job B")** — **now unblocked but still deferred, for a different reason.** SpliceAI is available for research use, so the licence objection is gone. What remains is that synVep is unmaintained with no stated licence, and the axis needs genomic coordinates and a splicing story that only helps a minority of queries. Ship codon *design* (job A) first, add SpliceAI-based splicing assessment as the first follow-on. The reason changed, so the decision should be revisited sooner than the rest.
- **Batch and whole-protein scans** — single mutation first; the scan is a loop once the single case is right.
- **FoldX as the stability engine** — available if you have an institutional affiliation (8.2 group 2), but ThermoMPNN stays the default: MIT, local, no eligibility question, and it keeps the commercial door open per the 8.3 footnote. Add FoldX as an optional comparison, not the primary.
- **Web interface** — unnecessary now. Claude Science is the interface.

### Rough effort

For one competent Python developer working with Claude Code, as calendar weeks of focused work. Revised down from 9–14 weeks: the capability went up, the build came down, because Claude Science absorbs the literature, narrative, rendering and compute layers. Two columns, because the choice in 9.2 changes the number.

| Piece | Standalone core | Leaning on Claude Science |
|---|---|---|
| Identifier resolution, isoform handling, sequence verification | 1–2 weeks | 1 week (call ProtVar `/mapping` for human) |
| Data fetch layer with caching (UniProt, AlphaFold, PDB/SIFTS, IntAct, BioGRID, M-CSA, ClinVar, gnomAD) | 2–3 weeks | 1 week (host connectors cover UniProt, PDB, Ensembl, ClinVar) |
| Conservation pipeline (UniRef90 + MMseqs2 + scoring) | 1 week | 1 week |
| ESM2-650M inference | 2–3 days | 1–2 days (host manages compute) |
| ThermoMPNN integration | 3–5 days | 3–5 days |
| Structural context classification | 1 week | 1 week |
| ELM motif matching + dbNSFP 'a' integration *(new in scope)* | 3–5 days | 3–5 days |
| Literature retrieval and notation matching | 1–2 weeks | 2–4 days (host connectors + reviewer agent) |
| Codon and primer design | 1 week | 1 week |
| Confidence model | 1 week | 1 week |
| Report generation and provenance | 3–5 days | ~0 (host generates auditable artifacts) |
| Reverse mode, silence only | 3–5 days | 3–5 days |
| Skill packaging and tool definitions *(new)* | — | 3–5 days |
| **Total** | **roughly 9–13 weeks** | **roughly 6–9 weeks** |

My recommendation is the hedge in 9.2: build the deterministic core standalone, ship the skill as the distribution. That is not the sum of both columns, because the core is the bulk of the work and the skill is a wrapper — call it **8–11 weeks** for both, which buys you independence from a beta product for roughly two weeks of extra work.

The two items most likely to overrun are unchanged: the data fetch layer, because every source fails differently and the identifier mapping is where the real work hides, and literature notation matching, because mutation notation is a long tail of special cases. Note that the second of these is the item Claude Science shrinks most, which is a point in favour of leaning on it.

A credible demo — one well-annotated enzyme, one mutation, the full report — is about two weeks either way. Build that first and show it to three bench scientists before building the rest. If you build it as a Claude Science skill, the demo is also the distribution, which it was not before.

---

## 13. What I am least sure of

In descending order of how much it would change the plan if I am wrong.

1. **~~That ProtVar's overlap should steer you away from the human variant case.~~ Resolved — I tested it; see section 2.2.** The conclusion held and hardened: do not rebuild it for human, do build for everything else. What I had wrong ran in ProtVar's favour on isoform mapping and annotation depth, and against it on data fidelity (it discards the ChEBI ligand identity on binding sites) and on FoldX quality control. One part is still open, and it is not a technical question: whether ProtVar is pleasant enough in daily use that a better interface over the same data would be worth building regardless. An API cannot tell me that — you would have to live in the web UI for a week.

   The test also created a new uncertainty that belongs at this level of importance. `MUTAGEN` coverage of 28% in human and 22% in *E. coli* tells me the annotation is common; it does not tell me whether it is *good enough*. A one-line summary such as "strongly reduced activity" may be all a scientist needs, in which case a large part of my literature-synthesis case collapses into a database lookup, or it may be too thin to act on, in which case the case stands. **Pull the `MUTAGEN` annotations for ten proteins you know well and judge whether they would have saved you a literature search.** That is now the cheapest high-value test available, and it directly sizes the main feature.
2. **That ThermoMPNN is an adequate substitute for FoldX.** The accuracy claim is my inference: neither page states a comparable figure and I found no head-to-head benchmark. Research use lowers the stakes here, because FoldX is now available to you if you have an institutional affiliation — so this has gone from a blocking question to a preference. I still recommend ThermoMPNN as the default (MIT, local, no eligibility test), but if its accuracy is poor on your protein class you now have a fallback you did not have in revision 1.
3. **That anyone besides you will use the non-human tool.** I am confident the gap exists, and section 2.2 quantified the data behind it. I am much less confident about uptake — and for a research tool that is the whole question, since there is no revenue signal to fall back on. The 995 *E. coli* proteins with mutagenesis annotations tell me the data is there; they do not tell me anyone wants it packaged. The cheapest test is social, not technical: show the two-week demo to three bench scientists outside your own field and see whether any of them asks for it again unprompted.

   Related, and new in revision 2: **whether building on a beta product is wise.** Claude Science shipped in June 2026 and its skill and connector interfaces may move. My hedge in 9.2 — standalone core, thin skill — costs about two weeks and removes the risk, so I am fairly confident in the hedge even though I am not confident about the platform's stability.
4. **The AlphaMissense accuracy figures.** I could not read the paper — *Science* returned 403, PMC served a reCAPTCHA. The auROC above 0.9 and Spearman near 0.5 come from figure captions on DeepMind's blog, not from the paper's text. Verify before quoting them to anyone.
5. **InterPro's licence.** Its licences page 404s and the site is JavaScript-rendered. I inferred permissiveness from EMBL-EBI's institutional policy, which is not the same as reading the licence. Confirm before shipping, since InterPro would carry your domain and site annotation.
6. **CoCoPUTs' licence and update cadence.** No licence is stated and no version or release date is given despite the claim of regular updates. US federal work is usually public domain, but that is my inference. One email settles it.
7. **Whether retrieval-augmented use of COSMIC counts as "training" under clause 4.6.** My reading is that it does not, but the clause does not address inference-time use. This matters less now, since 8.2 puts COSMIC in group 3 on eligibility grounds anyway, but if you are ever at an eligible institution it becomes the live question again. The safe reading is the 8.3 footnote: retrieval yes, training never.
8. **The ESM situation.** The agent that read `github.com/facebookresearch/esm` reports being served `Biohub/esm-archive`, archived 20 November 2026, and found no explicit weights licence — only MIT on the code. If the ESM weights' licence is genuinely unstated, that is a dependency risk at the heart of the stack. Research use makes this less urgent, but it does not make it go away, because an unstated licence is unstated for everyone. I did not verify it independently and it is recent enough to be in flux. Worth ten minutes before you depend on ESM2-650M.
9. **The three-reading framework in 8.0 itself.** I built it by reading the licence texts, not by asking any of these organisations how they apply them in practice. Licensors are often more relaxed than their terms, especially with individual academics — and occasionally stricter. If any single source matters enough to the design, email them; the answer is usually free and fast, and it beats my reading of their text. The two worth asking are Cell Signaling Technology about PhosphoSitePlus data access, and CRG about whether an unaffiliated researcher qualifies for a FoldX academic licence.

Two smaller ones: PhosphoSitePlus's July 2026 terms are recent enough that secondary sources, including dbNSFP-adjacent tooling and several published papers, still describe the old CC BY-NC-SA 3.0 terms — if you have seen the permissive version quoted somewhere, that is why, and the terms page is the authority. And the Missense3D 2019 accuracy figures remain unread, so the only number I quote for it is the 84%-versus-98% specificity comparison from the Missense3D-PPI listing, which is a PubMed snippet rather than a paper I read.

---

## 14. Appendix: does UniProt `MUTAGEN` replace a literature search?

Section 13 item 1 called this the cheapest high-value test available. I ran it on 2 December 2026 over twelve proteins spanning your bench history, pulling `MUTAGEN` features from UniProt's REST API. The answer is **no, and the reason is more useful than the answer.**

| Protein | Accession | Domain | `MUTAGEN` features | Distinct papers | With a PubMed citation |
|---|---|---|---|---|---|
| APP | P05067 | Alzheimer's | 41 | 27 | 40 |
| SOD1 | P00441 | ALS | 14 | 7 | 14 |
| MAPT (tau) | P10636 | Alzheimer's | 14 | 0 | **0** |
| POLG | P54098 | Mitochondrial replication | 13 | 7 | 13 |
| APOE | P02649 | Alzheimer's diagnostics | 10 | 4 | 10 |
| KRAS | P01116 | Cancer / TCR target | 8 | 5 | 8 |
| TARDBP (TDP-43) | Q13148 | ALS | 7 | 3 | 7 |
| B2M | P61769 | pMHC | 3 | 3 | 3 |
| FUS | P35637 | ALS | **0** | 0 | 0 |
| SipD | Q56026 | *Salmonella* T3SS | **0** | 0 | 0 |
| YopE | P31492 | *Yersinia* T3SS | **0** | 0 | 0 |
| InvG / SctC | P35672 | *Salmonella* T3SS | **0** | 0 | 0 |

**Finding 1 — your own domain is empty.** All three type III secretion proteins have zero `MUTAGEN` annotations, despite decades of published alanine scanning and domain-deletion work on each. The 22% coverage figure for *E. coli* K-12 in section 2.2 does not generalise: K-12 is the best-annotated bacterium in existence, and the figure says nothing about virulence proteins in *Salmonella* or *Yersinia*. **This is the single most important result here.** It means the literature-synthesis feature is not redundant — it is the only route to this information for exactly the proteins the tool is being built for.

**Finding 2 — coverage is idiosyncratic, not proportional to study.** FUS has zero, despite being one of the three best-known ALS genes with a large mutagenesis literature. So you cannot predict from a protein's prominence whether the annotation will be there, which means the tool must always run the literature path and treat `MUTAGEN` as a bonus when present, rather than checking the field first and falling through. That inverts the recommendation I gave in section 7 item 1.

**Finding 3 — presence of the feature is not evidence.** All 14 of MAPT's `MUTAGEN` annotations carry **no PubMed citation at all**. They exist as curated statements with no experimental source attached. Under section 10's tier scheme they are not tier A, and a tool that treated "has a `MUTAGEN` annotation" as experimental evidence would mis-tier every one of them. This is direct vindication of keying confidence on the ECO code rather than on the presence of a field.

**Finding 4 — where it is rich, it is genuinely excellent.** The good entries are better than I expected:

- SOD1 `H81A` — "Loss of zinc binding and enhanced tendency to form aggregates; when associated with A-84", three PMIDs
- KRAS `Q61L` — "Promotes GTP binding", PMID 39809765
- APP `C144S` — "Binds copper. No dimer formation. No copper reducing activity.", two PMIDs
- TARDBP `S48E` — "Complete loss of self-oligomerization", PMID 29438978

For a protein like APP, 41 annotations across 27 papers is a real literature review someone else already did, and it would have saved a search.

**Finding 5 — two parsing traps that will produce wrong answers if ignored.** First, descriptions are terse (median 35 to 77 characters) and frequently **conditional**: "when associated with A-84" means the phenotype was measured in a double mutant. Reporting that as the single-mutant phenotype would be a substantive error, and the qualifier is in free text, not a structured field. Second, positions are not always single residues — TARDBP returns entries like `?103?` with no residue identity, and multi-residue replacements appear as `LIVLGL106DIDLGD`, `KRGR99NQGG` and `FG51EE`. Your data model needs to represent multi-residue and under-specified mutagenesis, and your display needs to refuse to compress them into a single substitution.

**Net effect on the plan.** `MUTAGEN` is a cheap, high-value lookup that belongs in the MVP (section 12 item 2) — but it does not substitute for literature retrieval, and the hedge I added to section 7 item 1 was too pessimistic. Query it, show it with its evidence code, carry the conditional qualifier verbatim, and run the literature path regardless.

---
