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
| What if the position has no fold? | When MobiDB places the residue in a disordered region, the report stops declining and says instead what that region binds, whether it folds when it binds, and what the substitution does to the charge and proline content the region runs on. Every binding element names the resource that curated it |
| How constrained is the position? | Aligns the UniRef50 cluster's members to this protein and reports what they carry here: fraction identical, Shannon entropy, and whether the family already tolerates the residue you are introducing |
| What do the papers say? | Searches Europe PMC and has a language model read what comes back. Every claim it reports carries the sentence it came from, quoted verbatim and checked against the retrieved text. Off by default |
| Did any of this change since I read it? | Records what the evidence looked like, then tells you when the sequence is revised, a paper you relied on is retracted, the evidence tier moves, or a new record appears at the position. Silent otherwise |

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

## Try it in a browser

`app.py` is a small web front end for people who should not have to install Python
to see what the tool does.

```bash
.venv/bin/pip install gradio && .venv/bin/python app.py
```

It then runs at `http://127.0.0.1:7860`. It binds to the loopback address unless the
host sets `SPACE_ID`, so running it locally does not publish it to the network you
happen to be sitting on. Any host that runs `python app.py` will serve it; Hugging
Face Spaces needs this file and `requirements.txt` and no other configuration.

**It never reads a key from its environment.** The literature step in the web app
uses only a key typed into its box by the person in front of it, and nothing else.
On a public deployment the environment holds the deployer's key, and a fallback to
it would let every visitor spend someone else's money. `tests/test_app.py` pins that
behaviour: it sets `ANTHROPIC_API_KEY` and asserts that a visitor who types nothing
cannot reach the step. The key is used for that one request, is not written
anywhere, and is stripped from the rendered report if it ever appears in it.

The front end computes nothing. It parses two boxes, calls the same `assess`
function the command line calls, and renders the same markdown. Delete it and the
tool is unchanged.

## Usage

```bash
mutandis P00918 H94A                  # accession
mutandis CAH2_HUMAN p.His94Ala        # entry name, HGVS notation
mutandis "CA2 human" H94A             # gene name plus organism
mutandis P04637 R175H --out p53.md    # write a file
mutandis P00918 H94A --no-structure   # skip the AlphaFold download
mutandis P00918 H94A --no-conservation # skip the homologue alignment (the slow step)
mutandis P04637 P72R --no-disorder    # skip the MobiDB lookup
mutandis --sources                    # every data source and its licence
mutandis P00918 H94A --watch          # and remember what the evidence said
mutandis --check                      # tell me what changed since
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

## Watching for the changes that would change your mind

A report is a photograph of the evidence on the day it was written. The evidence
moves. UniProt revises sequences and annotations every eight weeks, papers are
retracted, and a curator eventually reads the paper that settles the question. None
of that reaches you. You keep the report, and it keeps looking right.

```bash
mutandis P00918 H94A --watch      # report as usual, and record what it rested on
mutandis --check                  # what moved; prints nothing when nothing did
mutandis --watching               # what is being watched, and when each was checked
mutandis P00918 H94A --forget     # stop
```

`--check` is built for a scheduler. It prints nothing and exits 0 when nothing
moved, and exits 10 when something did, so a cron line needs no output parsing:

```bash
0 7 * * 1 /path/to/mutandis --check --state ~/lab/watch.json
```

Four things reach you, and they are the four that would change what you do next.

1. **The sequence changed.** Position 94 is no longer the residue you named. Every
   primer, construct and conclusion downstream of the old numbering is wrong. This
   is the one I built the watch for: it is silent, it is not rare, and I know of
   nothing else that warns about it. When the residue itself changed, the message
   says which letter it was and which it is now.
2. **A paper you relied on was retracted,** or had an expression of concern
   published against it. The check runs over the papers behind the records at your
   position, including the ones a language model quoted if you used `--literature`.
3. **The evidence tier moved.** An axis that rested on a curator's inference now
   rests on a measurement, or the record it rested on is gone and the old report
   overstates that axis.
4. **A new record appeared at the exact position:** a mutagenesis experiment, a
   population variant, or a functional-site annotation.

Everything else is one line under "For the record" and never a reason to interrupt
anyone. The discipline matters more than the detection. A watch that mails you
every annotation edit gets filtered into a folder nobody reads, and then it is
worse than nothing, because you believe you are being watched over. So a reworded
annotation is not an event: record identity is built from positions and residues,
never from the curator's prose. An entry-version bump with nothing behind it is not
an event. And each change is reported once — the baseline moves to what is true
now, and the next run is quiet.

Three deliberate limits, because each is a way the watch could mislead you.

- **It never calls a language model.** A watch runs unattended, and a step that
  costs money and gives a different answer each time has no business running
  unattended. Where your baseline used `--literature`, that axis is left out of the
  tier comparison and said so, rather than being silently downgraded when the model
  does not run again. The papers it quoted are still checked for retraction, which
  is the part that matters and the part that is deterministic.
- **It re-runs the assessment with the flags the baseline used,** so a report taken
  with `--no-structure` is never compared against one with a structure. That one
  rule removes the whole class of false alarms where a tool reports its own
  configuration back to you as a discovery.
- **A watch that cannot be checked says so.** A network failure is reported, not
  swallowed. A monitor that fails quietly is worse than no monitor, and this is the
  failure mode that would make the whole idea dishonest.

The watch list is plain JSON at `~/.local/state/mutandis/watch.json`, or wherever
`--state` points. It is kept outside the cache on purpose: `--clear-cache` must not
be able to erase a baseline, because losing one turns the next check into a first
run, which reports nothing. It keeps a short history per mutation, so you can also
answer the question the other way round — what did the evidence say on the day I
ordered those primers?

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
- **No phase-separation call.** The disorder section reports what a region is built from. It does not say whether a substitution changes the protein's tendency to form condensates: the curated evidence for that is thin and the sequence rules are still argued over.
- **Disorder annotation is retrieval, not prediction.** Binding elements come from curators who read a paper, and the report names which resource drew each one. Where only a predictor has an opinion, the report says so and does not promote it.
- **No interface energetics.** Whether a residue lies in a protein-protein
  interface needs co-complex structures, which this version does not fetch.
- **The literature step guarantees the sentence, not the reading of it.** The quote
  check proves the sentence is really in the paper. It does not prove the model
  understood it. A real sentence can be paraphrased wrongly — the commonest way
  would be to read a result for one construct as a result for another — so the quote
  is printed in full and the paraphrase sits above it, where you can disagree with
  it. Treat the step as a reading list with the relevant sentences pulled out, not as
  a finding.
- **A model can decline the task.** Reading a paper about a disease protein is an
  ordinary request, but a model may still refuse it, and `claude-opus-5-5` does for
  TP53 papers when the output schema is attached. The report says every request
  failed, rather than reporting an empty result, and `--literature-model` lets you
  name another one. The default is the model that was checked against live requests.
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
- **The watch checks on the schedule you give it, and nothing is live.** The
  sources release on a cycle of weeks, so a weekly check loses nothing and a
  five-minute one would only cost EBI requests. Do not read it as real-time
  surveillance: it is a record of what the evidence said, compared against what it
  says now, whenever you ask.
- **The watch only sees what the tool itself can retrieve.** A paper published
  today that nobody has curated into UniProt is not a new record at your position,
  and the watch will not mention it. It watches the databases, not the field.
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
  disorder.py    MobiDB: disordered regions, the binding elements inside them,
                 the binding mode, and the region chemistry a substitution moves
  primers.py     reading-frame search and site-directed mutagenesis design
  chemistry.py   BLOSUM62, volumes, hydropathy — published constants
  literature.py  Europe PMC retrieval and quote-checked extraction — the only
                 module that calls a language model, and a leaf: it imports the
                 core and nothing in the core imports it
  monitor.py     the watch: what was true, what is true now, and which of the
                 differences is worth telling a human about. Also a leaf, and it
                 never calls a language model
  evidence.py    ECO codes to evidence tiers; per-axis confidence
  assess.py      the four questions, answered separately, plus the bottom line
  report.py      markdown rendering; computes nothing
  sources.py     the licence registry the code enforces
  codon.py       the standard genetic code
app.py           web front end: two text boxes over the same assess call. Computes
                 nothing, and uses only a key typed in by the visitor
requirements.txt for a hosted deployment of app.py
```

Nothing in `src/mutandis/` depends on a language model. That boundary is enforced
by layout rather than convention, because it is the one decision in the project
that would be hard to reverse later.
