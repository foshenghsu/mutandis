# mutandis

Assess a single point mutation in any protein — disease-associated proteins and the
partners they bind — and say plainly what is known, what is inferred, and what the
tool cannot tell you.

Give it a protein and a substitution. It retrieves the evidence that exists for
that exact residue, computes the geometry around it from a structure, describes
what the swap changes chemically, and grades every statement by the quality of the
evidence behind it.

The name comes from *mutatis mutandis*. In Latin *mutandis* is "the things that
must be changed" — which is what a point mutation is, and what the reverse-design
mode is meant to hand back.

```bash
mutandis P00918 H94A
```

## Why I built this

I make point mutations at the bench. Every one starts the same way: open UniProt and
check whether the residue is annotated, open a structure and look at what sits near
it, search for anyone who has mutated it before, then decide. That assembly is slow,
I do it by hand each time, and it produces nothing reusable — the reasoning stays in
my head and the next person starts over.

The tools that automate it answer a different question. ProtVar does the human
variant assessment well, and if all you want is a pathogenicity read on a human
missense variant you should use it instead of this. But that is rarely the question I
have. Mine is "what will this substitution do to this protein, and to the partner it
binds" — and that question does not stay inside one species. The disease protein is
human; the tractable experiment is often in a model organism's ortholog; the
interacting partner may be characterised in neither. A single score between 0 and 1
spans none of that, and it cannot tell you whether it rests on a measured enzyme
assay or on a rule that nobody has ever checked.

So this tool does the assembly and shows its working. It answers four questions
separately, stamps each answer with the quality of the evidence behind it, and
declines the ones it cannot support. **It does not make better predictions than the
established predictors, and it does not try to.** What it produces is a page you can
argue with rather than a number you cannot interrogate — and for proteins outside the
human variant databases, that is the difference between a starting point and a dead
end.

## What it does not try to be

For human variants, [ProtVar](https://www.ebi.ac.uk/ProtVar/) already does the
forward assessment well, and it does things this tool does not: genomic-to-protein
mapping across 169 million positions, population frequencies, and precomputed
stability predictions. If you have a human missense variant and want a
pathogenicity read, use ProtVar.

This tool exists for the cases ProtVar does not cover, and it is built around
three judgements:

**It works on any organism.** ProtVar is human-only. Bacterial, fungal and plant
enzymes are where the design questions actually arise for most bench work.

**It reports evidence tiers, not a score.** A measured enzyme activity for the
exact substitution, a disease association in a population, a curator's inference
from a homologue, and a rule firing over a model are four different things. They
are labelled as four different things. There is no overall number, because a
single number lets a well-supported structural call carry an unsupported claim
about protein-protein interactions.

**It refuses to produce numbers it has not earned.** There is no pathogenicity
score and no ddG in kcal/mol. Those belong to calibrated predictors, and this tool
names the gap rather than filling it. The "Not assessed" section of every report
is not an apology — it is the part that stops the output being read as more than
it is.

## Where the language model is, and what it is not allowed to do

UniProt is excellent and incomplete. A curator reads a fraction of what is
published, and the fraction is smallest for exactly the proteins that have no
model-organism community behind them. That gap is not a database failure — it is
what curation costs. A model can read the papers the curator did not get to.

So `--literature` searches Europe PMC for papers that name this protein and this
residue, and has a model read each one and report what it says. The step is off by
default, needs your own API key, and costs money per run. Four rules are enforced in
code rather than asked for in a prompt:

**No claim survives without a verbatim quote that is really in the text.** The quote
is checked as a substring of the exact string the model was given, forgiving
whitespace, a handful of unicode dashes, and case, and nothing else. A reworded
sentence fails. An invented number fails. A claim whose quote cannot be found is
discarded, not downgraded, and the report says how many were thrown away.

**The model never grades its own evidence.** It picks an axis and a scope from fixed
lists it cannot extend. The tier is assigned by the tool: `reported`, which ranks
below UniProt's `direct`, because a curator reading a paper is more reliable than an
extractor reading one. A claim only counts towards the tier when the paper concerns
this exact substitution. "This residue matters" is shown, and does not become
"this change matters".

**One paper per request.** The model is never asked to summarise across papers, rank
them, or reach a verdict. It does not write the bottom line and it does not say
whether to make the mutation.

**Everything it produces is marked as its own.** Extracted claims are rendered apart
from curated ones, under their own heading, with the quote as a block quote and the
model's one-line reading above it. The report names the model that ran.

The architecture enforces the same separation. `literature.py` imports the core and
nothing in the core imports it. Delete the file and the tool still runs, with no API
key and no call to anyone. The deterministic assessment is the product; this adds a
layer of cited quotation on top of it.

What it is deliberately not: there is no AI-generated score, no model-predicted
structure, no chat interface over the report, and no model-written verdict.

## What it answers

| Question | How |
|---|---|
| Does it change function? | UniProt `MUTAGEN` records for this exact substitution, `Natural variant` records, catalytic and ligand-site annotations, and distance to the nearest annotated site |
| Is the structural effect disrupting or neutral? | Stated rules over pLDDT, burial, secondary structure and published residue volumes — shown, not hidden |
| Does it affect protein-protein interactions? | Curator statements naming a partner. Declined when there are none, rather than guessed |
| Does it affect post-translational modification? | `MOD_RES` and glycosylation annotations at the position. Stays quiet where the residue's role is already established as something else |
| How constrained is the position? | Aligns the UniRef50 cluster's members to this protein and reports what they carry here: fraction identical, Shannon entropy, and whether the family already tolerates the residue you are introducing |
| What do the papers say? | Searches Europe PMC and has a language model read what comes back. Every claim it reports carries the sentence it came from, quoted verbatim and checked against the retrieved text. Off by default |
| How do I build it? | Site-directed mutagenesis primers designed against **your** template, with Tm, GC and the things that would make them fail |

## A worked example

`H94A` in human carbonic anhydrase 2 is one of the three zinc-coordinating
histidines. The report says:

- **Function — tier `experimental`.** Position 94 is an annotated Zn(2+) binding
  site (ChEBI:CHEBI:29105). Five other substitutions at the same position have
  been measured: *"Strongly reduced CO2 hydrase and p-nitrophenyl acetate esterase
  activities, impaired stability of zinc binding"* (PMID:8431430, PMID:9398308).
  The caveat is stated: evidence that the position matters is not evidence that
  this particular replacement behaves like the ones that were measured.
- **Structure — tier `predicted`.** Disrupting: removes 65 Å³ from a buried
  position, which tends to leave a cavity. pLDDT 98.8, 26 heavy-atom neighbours
  within 8 Å, in a β-strand, 2.9 Å from the next zinc-coordinating residue.
- **Interactions — declined.** No annotation at this position names a partner, and
  this version does not retrieve co-complex structures.
- **PTM — declined,** with the reason: the position's role as a binding site is
  established, so listing the modifications histidine can carry in general would
  be noise.
- **Constraint — invariant.** 92 of 92 aligned homologues across 71 organisms carry
  histidine here, and not one carries alanine.

The bottom line it prints is the synthesis: *one of 3 residues contacting Zn(2+)
(positions 94, 96, 119)*. That sentence is the thing a reader wants first, and it is
assembled from three separate annotations that each look unremarkable alone.

For `P04637 R175H` (TP53, Li-Fraumeni) the function tier is `observed` rather than
`experimental`, and the headline says why: the substitution is recorded in people,
which is strong evidence the residue matters and no evidence about how.

`Q13148 A315T` (TDP-43, ALS) shows why the axes are kept apart. The structural call
is "probably neutral for the fold" — pLDDT 41, solvent-exposed, five neighbours — and
the constraint is invariant across 190 homologues in 131 organisms. Both are correct.
Disordered does not mean unconstrained, and A315T does not act by destabilising a
fold. A tool that collapsed these into one score would have to pick one and would
pick the wrong one. This one reports the disagreement and leaves it to you.

## Install

Needs Python 3.10 or later.

```bash
python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"
```

```bash
.venv/bin/python -m pytest
```

## Usage

```bash
mutandis P00918 H94A                  # accession
mutandis CAH2_HUMAN p.His94Ala        # entry name, HGVS notation
mutandis "CA2 human" H94A             # gene name plus organism
mutandis P04637 R175H --out p53.md    # write a file
mutandis P00918 H94A --no-structure   # skip the AlphaFold download
mutandis P00918 H94A --no-conservation # skip the homologue alignment (the slow step)
mutandis --sources                    # every data source and its licence
```

To read the literature, pass `--literature` and set `ANTHROPIC_API_KEY`:

```bash
export ANTHROPIC_API_KEY=...
mutandis P0A6F5 D87A --literature                          # read 8 papers
mutandis P0A6F5 D87A --literature --papers 3               # read fewer, spend less
mutandis P0A6F5 D87A --literature --literature-model claude-haiku-5-5
```

Extraction is cached on the paper, the residue, the model and a hash of the text that
was read, so regenerating a report does not pay for it twice and gives the same
claims. A different model will give different ones, which is why the report names it.
Install the extra with `pip install -e '.[literature]'`.

For primers, pass your construct:

```bash
mutandis P00918 H94A --template my_plasmid.fasta
```

The template is required rather than fetched, and that is deliberate. A primer has
to anneal to the DNA in your tube. Most constructs are codon-optimised synthetic
genes or a native gene in a particular vector, and neither matches the genomic
coding sequence a database would return. The tool finds the reading frame itself,
searching both strands, confirms the template really encodes this protein at this
position, and refuses if it does not — so a template for the wrong isoform or the
wrong gene is caught rather than silently used.

A full run takes a few seconds; the homologue alignment is almost all of it, and
scales with protein length. Everything is cached, so a repeat is instant.

Notation is flexible: `D156A`, `p.D156A`, `Asp156Ala`, `p.Asp156Ala`,
`p.(Asp156Ala)`, and lower case. Nucleotide-level HGVS, indels and frameshifts are
refused with an explanation rather than mis-parsed.

## Verification before anything else runs

Every substitution is checked against the real sequence before a single prediction
is made, and a mismatch stops the run:

```
$ mutandis P00918 D94A
mutandis: D94A does not match the sequence: position 94 is H, not D.

  P00918 (CAH2_HUMAN), sequence version 2, 260 residues.
  If your numbering comes from a different isoform, give that accession directly.
```

This matters more than it looks. A position taken from the wrong isoform, or from a
construct numbered without its signal peptide, produces a report that is wrong in
every section while looking exactly like a correct one. Where the offset is one
residue the error message says so, because that is nearly always what happened.

Each report pins the sequence it was computed against as
`accession.version:CRC64`, so a report generated against a since-revised sequence
is detectable rather than quietly stale.

## Honest limitations

These are design decisions, not a backlog apology. Each one is a thing the tool
could appear to do and deliberately does not.

- **No stability prediction.** No ddG. That number belongs to ThermoMPNN or FoldX.
- **No pathogenicity call.** No clinical interpretation of any kind.
- **Conservation is a star alignment, not a curated multiple alignment.** Every
  homologue is aligned to this protein pairwise and the frequencies tallied over
  those alignments. That is reliable for "what sits opposite this residue" and not
  for anything needing consistent columns across the family. It also measures which
  organisms have been sequenced as much as it measures constraint: a residue can
  look invariant because the cluster is one genus sampled forty times. The cluster
  size and the organism count are printed so you can judge.
- **No deep-mutational-scan or DMS-calibrated fitness estimate.**
- **No interface energetics.** Whether a residue lies in a protein-protein
  interface needs co-complex structures, which this version does not fetch.
- **The literature step guarantees the sentence, not the reading of it.** The quote
  check proves the sentence is really in the paper. It does not prove the model
  understood it. A real sentence can be paraphrased wrongly — the commonest way
  would be to read a result for one construct as a result for another — so the quote
  is printed in full and the paraphrase sits above it, where you can disagree with
  it. Treat the step as a reading list with the relevant sentences pulled out, not as
  a finding.
- **Its recall depends on a keyword search.** Papers are found by name and residue
  notation. A paper that discusses the residue without naming it the way the query
  expected is not seen, and the report prints each query with its hit count so you
  can judge how wide the net was. Where the search falls through to matching the
  residue alone, it can return papers about a same-numbered residue in an unrelated
  protein; the model is told to return nothing for those, and that instruction is a
  mitigation rather than a guarantee.
- **UniProt's mutagenesis records are a shortcut that exists for some proteins and
  not others.** In a thirteen-protein test, four had none at all — including every
  bacterial type III secretion protein tested — so their absence in a report means
  nothing. That is the gap `--literature` is for.
- **No splicing or mRNA modelling,** including for synonymous changes.
- **No reverse design mode.** Asking "which mutation would silence this enzyme?"
  is tractable for silencing and much harder for enhancing; neither is implemented.
- **Burial is a neighbour count**, not a solvent-accessibility calculation, and it
  is labelled as coarse everywhere it appears.
- **The structural call is rule-based.** The rules are printed with the result so
  you can disagree with them.

See [SCOPING.md](SCOPING.md) for the full design analysis, including the benchmark
numbers for the predictors not yet wired in, and the licence review behind the
source choices.

## Licensing

The code is MIT. **The data it retrieves is not.** By default the tool contacts
only sources that are open for any use: UniProtKB, AlphaFold DB, RCSB PDB, IntAct,
M-CSA and Europe PMC. Sources that are free only for non-commercial research are
registered but never contacted, and the exclusions are deliberate: PhosphoSitePlus
withholds any download right absent a written agreement, and COSMIC forbids every
licensee from using its data to train AI models.

Two standing rules hold regardless: restricted data is used for retrieval only and
never for training, and nothing is vendored into this repository.

`--literature` sends retrieved article text to a language model for inference. The
step is off by default and uses your own key. Per-article licences in the
open-access subset differ and some are CC BY-NC, so a commercial user has a question
to answer that an academic user does not, and retention and training terms are your
provider's rather than this tool's. See [NOTICE.md](NOTICE.md) for every source, its
licence, who qualifies, and that rule in full.

## Project layout

```
src/mutandis/
  notation.py    parsing and sequence verification; refuses rather than guesses
  uniprot.py     retrieval, feature-parsing rules, functional-site grouping
  structure.py   AlphaFold coordinates, pLDDT, heavy-atom distances
  conservation.py homologue retrieval and per-position constraint
  primers.py     reading-frame search and site-directed mutagenesis design
  chemistry.py   BLOSUM62, volumes, hydropathy — published constants
  literature.py  Europe PMC retrieval and quote-checked extraction — the only
                 module that calls a language model, and a leaf: it imports the
                 core and nothing in the core imports it
  evidence.py    ECO codes to evidence tiers; per-axis confidence
  assess.py      the four questions, answered separately, plus the bottom line
  report.py      markdown rendering; computes nothing
  sources.py     the licence registry the code enforces
  codon.py       the standard genetic code
```

Nothing in `src/mutandis/` depends on a language model. That boundary is enforced
by layout rather than convention, because it is the one decision in the project
that would be hard to reverse later.
