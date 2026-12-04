# mutandis

Assess a single point mutation in any protein — disease-associated proteins and
the partners they bind — and say plainly what is known, what is inferred, and
what the tool cannot tell you.

Give it a protein and a substitution. It retrieves the evidence that exists for
that exact residue, computes the geometry around it from a structure, describes
what the swap changes chemically, and grades every statement by the quality of
the evidence behind it.

The name comes from *mutatis mutandis*. In Latin *mutandis* is "the things that
must be changed" — which is what a point mutation is.

```bash
mutandis P00918 H94A
```

## Why I built this

I make point mutations at the bench. Every one starts the same way: open UniProt
and check whether the residue is annotated, open a structure and look at what
sits near it, search for anyone who has mutated it before, then decide. That
assembly is slow and it produces nothing reusable: the reasoning stays in my
head and the next person starts over.

The tools that automate it answer a different question.
[ProtVar](https://www.ebi.ac.uk/ProtVar/) does the human variant assessment well
— genomic-to-protein mapping across 169 million positions, population
frequencies, precomputed stability predictions — and if all you want is a
pathogenicity read on a human missense variant you should use it instead of
this. But that is rarely the question I have. Mine is "what will this
substitution do to this protein, and to the partner it binds" — and that
question does not stay inside one species. The disease protein is human; the
tractable experiment is often in a model organism's ortholog; the interacting
partner may be characterised in neither. A single score between 0 and 1 spans
none of that.

So this tool does the assembly and shows its working. **It does not make better
predictions than the established predictors, and it does not try to.** What it
produces is a page you can argue with rather than a number you cannot
interrogate — and for proteins outside the human variant databases, that is the
difference between a starting point and a dead end.

## What it does not try to be

This tool exists for the cases ProtVar does not cover, and it is built around
three judgements:

**It works on any organism.** ProtVar is human-only. Bacterial, fungal and plant
enzymes are where the design questions actually arise for most bench work.

**It reports evidence tiers, not a score.** A measured enzyme activity for the
exact substitution, a disease association in a population, a curator's inference
from a homologue, and a rule firing over a model are four different things, and
they are labelled as four different things. There is no overall number, because
a single number lets a well-supported structural call carry an unsupported claim
about protein-protein interactions.

**It refuses to produce numbers it has not earned.** It computes no pathogenicity
score and no ddG in kcal/mol. Those belong to calibrated predictors, so it
retrieves two that publish their own error — AlphaMissense's score and FoldX's
stability change, both from ProtVar — reports each with that error beside it, and
names the gaps it still does not fill. It runs no force field and no model of its
own. The "Not assessed" section of every
report is the part that stops the output being read as more than it is.

## Where the language model is, and what it is not allowed to do

UniProt is excellent and incomplete. A curator reads a fraction of what is
published, and the fraction is smallest for exactly the proteins that have no
model-organism community behind them. A model can read the papers the curator
did not get to.

So `--literature` searches Europe PMC for papers that name this protein and this
residue, and has a model read each one. The step is off by default, needs your
own API key, and costs money per run. Four rules are enforced in code rather
than asked for in a prompt:

**No claim survives without a verbatim quote that is really in the text.** The quote
is checked as a substring of the exact string the model was given, forgiving
whitespace, a handful of unicode dashes, and case, and nothing else. A reworded
sentence fails, an invented number fails, and a claim whose quote cannot be
found is discarded rather than downgraded.

**The model never grades its own evidence.** It picks an axis and a scope from fixed
lists it cannot extend. The tier is assigned by the tool: `reported`, which
ranks below UniProt's `direct`, because a curator reading a paper is more
reliable than an extractor reading one. "This residue matters" is shown, and
does not become "this change matters".

**One paper per request.** The model is never asked to summarise across papers, rank
them, or reach a verdict. It does not write the bottom line.

**Everything it produces is marked as its own.** Extracted claims are rendered apart
from curated ones, under their own heading, with the quote as a block quote and
the model's one-line reading above it. The report names the model that ran.

The architecture enforces the same separation. `literature.py` imports the core
and nothing in the core imports it. Delete the file and the tool still runs,
with no API key and no call to anyone.

There is no language-model score, no model-predicted structure, no chat interface
over the report, and no model-written verdict.

## What it answers

| Question | How |
|---|---|
| Does it change function? | UniProt `MUTAGEN` records for this exact substitution, `Natural variant` records, catalytic and ligand-site annotations, and distance to the nearest annotated site |
| Is the structural effect disrupting or neutral? | Stated rules over pLDDT, burial, secondary structure and published residue volumes — shown, not hidden — beside FoldX's precomputed ddG, retrieved from ProtVar and read against the force field's own published error of 0.81 kcal/mol |
| Does it affect protein-protein interactions? | Curator statements naming a partner. Declined when there are none, rather than guessed |
| Does it affect post-translational modification? | `MOD_RES` and glycosylation annotations at the position. Stays quiet where the residue's role is already established as something else |
| What if the position has no fold? | When MobiDB places the residue in a disordered region: what that region binds, whether it folds when it binds, and what the substitution does to the charge and proline content the region runs on. Every binding element names the resource that curated it |
| Is it likely pathogenic? | Retrieves AlphaMissense's score for this exact substitution from ProtVar and applies the published thresholds. The one model output in the report, in a section of its own, and marked weak where the position is disordered. Human missense changes only |
| How constrained is the position? | Aligns the UniRef50 cluster to this protein and reports what it carries here: fraction identical, Shannon entropy, and whether the family already tolerates the residue you are introducing |
| What do the papers say? | Searches Europe PMC and has a language model read what comes back. Every claim carries the sentence it came from, quoted verbatim and checked against the retrieved text, plus the article's own licence. bioRxiv and medRxiv preprints are included and marked as unrefereed, at a tier of their own. Off by default |
| Did any of this change since I read it? | Records what the evidence looked like, then tells you when the sequence is revised, a paper is retracted, the tier moves, or a new record appears at the position. Silent otherwise |

## A worked example

`H94A` in human carbonic anhydrase 2 is one of the three zinc-coordinating
histidines. The report says:

- **Function — tier `experimental`.** Position 94 is an annotated Zn(2+) binding
  site (ChEBI:CHEBI:29105). Five other substitutions at the same position have
  been measured: *"Strongly reduced CO2 hydrase and p-nitrophenyl acetate esterase
  activities, impaired stability of zinc binding"* (PMID:8431430, PMID:9398308).
  The caveat is stated: evidence that the position matters is not evidence about
  this particular replacement.
- **Structure — tier `predicted`.** Disrupting: removes 65 Å³ from a buried
  position, which tends to leave a cavity. pLDDT 98.8, 26 heavy-atom neighbours
  within 8 Å, in a β-strand, 2.9 Å from the next zinc-coordinating residue. The
  retrieved ddG is +0.71 kcal/mol, inside FoldX's own error, and the report says
  plainly that the volume rule and the force field disagree about this residue
  rather than quietly keeping one of them. Neither is a measurement, and the
  function axis is where the answer lives: the fold may well survive, and the
  enzyme does not.
- **Interactions — declined.** No annotation at this position names a partner, and
  this version does not retrieve co-complex structures.
- **PTM — declined,** with the reason: the position's role as a binding site is
  established, so listing what histidine can carry in general would be noise.
- **Constraint — invariant.** 92 of 92 aligned homologues across 71 organisms carry
  histidine here, and not one carries alanine.

The bottom line it prints is the synthesis: *one of 3 residues contacting Zn(2+)
(positions 94, 96, 119)*, assembled from three separate annotations that each
look unremarkable alone.

`P04637 R175H` and `P04637 R273H` are both p53 hotspots and both get a
different structural answer. R175H retrieves +11.4 kcal/mol, fourteen times
FoldX's error, and the call is disrupting. R273H retrieves −0.4, inside that
error, and the call is probably neutral for the fold — which is the textbook
split between a conformational mutant and a DNA-contact mutant. Before the ddG
was wired in, neither residue fired a rule and the report said so.

`Q13148 A315T` (TDP-43, ALS) shows why the axes are kept apart. The structural
call is "probably neutral for the fold" — pLDDT 41, solvent-exposed, five
neighbours — and the constraint is invariant across 190 homologues in 131
organisms. Both are correct. Disordered does not mean unconstrained, and A315T
does not act by destabilising a fold. A tool that collapsed these into one score
would have to pick one and would pick the wrong one. AlphaMissense scores A315T
0.185 and classes it likely benign, which is the same trap from the other side:
the report prints that score and then says why to read it weakly at a disordered
position.

## Install

Needs Python 3.10 or later.

```bash
python3 -m venv .venv && .venv/bin/pip install -e ".[dev]"
```

```bash
.venv/bin/python -m pytest
```

## Try it in a browser

`app.py` is a small web front end for people who should not have to install
Python to see what the tool does.

```bash
.venv/bin/pip install gradio && .venv/bin/python app.py
```

It then runs at `http://127.0.0.1:7860`, bound to the loopback address unless
the host marks itself as hosted, so running it locally does not publish it to
the network you happen to be sitting on. Hugging Face Spaces needs this file and
`requirements.txt` and no other configuration.

**It never reads a key from its environment.** The literature step in the web app
uses only a key typed into its box by the person in front of it. On a public
deployment the environment holds the deployer's key, and a fallback to it would
let every visitor spend someone else's money. `tests/test_app.py` pins that
behaviour by setting `ANTHROPIC_API_KEY` and asserting that a visitor who types
nothing cannot reach the step. The key is used for that one request, is not
written anywhere, and is stripped from the rendered report if it ever appears in
it.

The front end computes nothing: it calls the same `assess` function the command
line calls and renders the same markdown.

## Usage

```bash
mutandis P00918 H94A                  # accession
mutandis CAH2_HUMAN p.His94Ala        # entry name, HGVS notation
mutandis "CA2 human" H94A             # gene name plus organism
mutandis P04637 R175H --out p53.md    # write a file
mutandis P00918 H94A --no-structure   # skip the AlphaFold download
mutandis P00918 H94A --no-conservation # skip the homologue alignment (the slow step)
mutandis P04637 P72R --no-disorder    # skip the MobiDB lookup
mutandis P04637 R175H --no-pathogenicity # skip the AlphaMissense lookup
mutandis P04637 R175H --no-stability  # skip the FoldX ddG lookup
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

Extraction is cached on the paper, the residue, the model and a hash of the text
that was read, so regenerating a report does not pay for it twice. Install the
extra with `pip install -e '.[literature]'`.

For primers, pass your construct:

```bash
mutandis P00918 H94A --template my_plasmid.fasta
```

The template is required rather than fetched, because a primer has to anneal to
the DNA in your tube, and most constructs are codon-optimised synthetic genes or
a native gene in a particular vector. The tool finds the reading frame itself,
searching both strands, confirms the template really encodes this protein at
this position, and refuses if it does not.

A full run takes a few seconds; the homologue alignment is almost all of it, and
scales with protein length. Everything is cached, so a repeat is instant.

Notation is flexible: `D156A`, `p.D156A`, `Asp156Ala`, `p.Asp156Ala`,
`p.(Asp156Ala)`, and lower case. Nucleotide-level HGVS, indels and frameshifts
are refused with an explanation rather than mis-parsed.

## Watching for the changes that would change your mind

A report is a photograph of the evidence on the day it was written. The evidence
moves: UniProt revises sequences and annotations every eight weeks, papers are
retracted, and a curator eventually reads the paper that settles the question.
None of that reaches you. You keep the report, and it keeps looking right.

```bash
mutandis P00918 H94A --watch      # report as usual, and record what it rested on
mutandis --check                  # what moved; prints nothing when nothing did
mutandis --watching               # what is being watched, and when each was checked
mutandis P00918 H94A --forget     # stop
```

`--check` is built for a scheduler: it exits 0 when nothing moved and 10 when
something did, so a cron line needs no output parsing.

```bash
0 7 * * 1 /path/to/mutandis --check --state ~/lab/watch.json
```

Four things reach you, and they are the four that would change what you do next.

1. **The sequence changed.** Position 94 is no longer the residue you named, so
   every primer, construct and conclusion downstream of the old numbering is wrong.
   This is the one I built the watch for: it is silent, it is not rare, and I know
   of nothing else that warns about it.
2. **A paper you relied on was retracted,** or had an expression of concern
   published against it. The check runs over the papers behind the records at your
   position, including the ones a language model quoted if you used `--literature`.
3. **The evidence tier moved.** An axis that rested on a curator's inference now
   rests on a measurement, or the record it rested on is gone.
4. **A new record appeared at the exact position:** a mutagenesis experiment, a
   population variant, or a functional-site annotation.

Everything else is one line under "For the record" and never a reason to
interrupt anyone. A watch that mails you every annotation edit gets filtered
into a folder nobody reads, and then it is worse than nothing, because you
believe you are being watched over. So a reworded annotation is not an event:
record identity is built from positions and residues, never from the curator's
prose. And each change is reported once — the baseline moves to what is true
now, and the next run is quiet.

Three deliberate limits, because each is a way the watch could mislead you.

- **It never calls a language model.** A step that costs money and gives a different
  answer each time has no business running unattended. Where your baseline used
  `--literature`, that axis is left out of the tier comparison and said so. The
  papers it quoted are still checked for retraction, which is the deterministic part.
- **It re-runs the assessment with the flags the baseline used,** so a report taken
  with `--no-structure` is never compared against one with a structure. That removes
  the whole class of false alarms where a tool reports its own configuration back to
  you as a discovery.
- **A watch that cannot be checked says so.** A network failure is reported, not
  swallowed.

The watch list is plain JSON at `~/.local/state/mutandis/watch.json`, or
wherever `--state` points, and it is kept outside the cache so `--clear-cache`
cannot erase a baseline. It keeps a short history per mutation, so you can also
answer the question the other way round — what did the evidence say on the day I
ordered those primers?

## Verification before anything else runs

Every substitution is checked against the real sequence before a single
prediction is made, and a mismatch stops the run:

```
$ mutandis P00918 D94A
mutandis: D94A does not match the sequence: position 94 is H, not D.

  P00918 (CAH2_HUMAN), sequence version 2, 260 residues.
  If your numbering comes from a different isoform, give that accession directly.
```

A position taken from the wrong isoform, or from a construct numbered without
its signal peptide, produces a report that is wrong in every section while
looking exactly like a correct one. Where the offset is one residue the error
message says so, because that is nearly always what happened.

Each report pins the sequence it was computed against as
`accession.version:CRC64`, so a report generated against a since-revised
sequence is detectable rather than quietly stale.

## Honest limitations

Each one is a thing the tool could appear to do and deliberately does not.

- **No ddG of its own.** The one reported is FoldX v5.0's, precomputed by
  EMBL-EBI over the human AlphaFold models and retrieved from ProtVar. No force
  field runs here, no second opinion is sought from ThermoMPNN, and a measured
  melting temperature is still worth more than either.
- **A ddG is only as good as the geometry under it.** Below pLDDT 70, and at any
  position the disorder sources place in a disordered region, the number is
  printed and no structural call is made from it. ProtVar cut the regions whose
  mean pLDDT fell below 50 before running FoldX, so many disordered positions
  have no number at all — TDP-43 A315T is one.
- **No clinical interpretation.** AlphaMissense's class is retrieved and printed;
  a clinical call needs ClinVar, the ACMG criteria and a person. AlphaMissense is
  not approved for clinical use, and the report says so every time it prints one.
- **A calibrated prediction is still a prediction.** It is fitted to human
  missense variants whose mechanism runs through a fold, so the report marks it
  weak where the position is disordered. Two of this file's own examples are the
  reason: TDP-43 A315T and alpha-synuclein A53T are both disease mutations in
  disordered regions, and both class as likely benign.
- **Conservation is a star alignment, not a curated multiple alignment.** Every
  homologue is aligned to this protein pairwise. That is reliable for "what sits
  opposite this residue" and not for anything needing consistent columns across the
  family. It also measures which organisms have been sequenced as much as it
  measures constraint: a residue can look invariant because the cluster is one genus
  sampled forty times. The cluster size and the organism count are printed so you
  can judge.
- **No deep-mutational-scan or DMS-calibrated fitness estimate.**
- **No phase-separation call.** The disorder section reports what a region is built
  from, not whether a substitution changes the protein's tendency to form
  condensates: the curated evidence for that is thin and the sequence rules are
  still argued over.
- **Disorder annotation is retrieval, not prediction.** Binding elements come from
  curators who read a paper, and the report names which resource drew each one.
  Where only a predictor has an opinion, the report says so.
- **No interface energetics.** Whether a residue lies in a protein-protein
  interface needs co-complex structures, which this version does not fetch.
- **A preprint is included and never promoted.** Europe PMC indexes bioRxiv and
  medRxiv, and those records have no PMID or PMCID; the parser used to require one
  and threw them away, which lost the most on-point paper for some mutants. They
  are kept now at a `preprint` tier, which ranks below a refereed paper and above
  a population observation, they are marked everywhere they appear, they cannot
  take the bottom line from a refereed paper, and they fall outside the retraction
  notices `--check` watches.
- **The literature step guarantees the sentence, not the reading of it.** The quote
  check proves the sentence is really in the paper. It does not prove the model
  understood it, so the quote is printed in full and the paraphrase sits above it,
  where you can disagree with it. Treat the step as a reading list with the relevant
  sentences pulled out, not as a finding.
- **A model can decline the task.** `claude-opus-5-5` refuses TP53 papers when the
  output schema is attached. The report says every request failed rather than
  reporting an empty result, and `--literature-model` lets you name another one. The
  default is the model that was checked against live requests.
- **Its recall depends on a keyword search.** A paper that discusses the residue
  without naming it the way the query expected is not seen, and the report prints
  each query with its hit count so you can judge how wide the net was. Where the
  search falls through to matching the residue alone it can return papers about a
  same-numbered residue in an unrelated protein; the model is told to return nothing
  for those, which is a mitigation rather than a guarantee.
- **UniProt's mutagenesis records are a shortcut that exists for some proteins and
  not others.** In a thirteen-protein test, four had none at all, so their absence
  in a report means nothing. That is the gap `--literature` is for.
- **The watch checks on the schedule you give it, and nothing is live.** The
  sources release on a cycle of weeks, so a weekly check loses nothing.
- **The watch only sees what the tool itself can retrieve.** A paper published today
  that nobody has curated into UniProt is not a new record at your position. It
  watches the databases, not the field.
- **No splicing or mRNA modelling,** including for synonymous changes.
- **No reverse design mode.** Asking "which mutation would silence this enzyme?" is
  not implemented.
- **Burial is a neighbour count**, not a solvent-accessibility calculation, and it
  is labelled as coarse everywhere it appears.
- **The structural call is rule-based.** The rules are printed with the result so
  you can disagree with them.

See [SCOPING.md](SCOPING.md) for the design analysis, the benchmark numbers for
the predictors not yet wired in, and the licence review behind the source
choices.

## Licensing

The code is MIT. **The data it retrieves is not.** By default the tool contacts
only sources that are open for any use: UniProtKB, AlphaFold DB, RCSB PDB,
IntAct, M-CSA and Europe PMC. Sources that are free only for non-commercial
research are registered but never contacted, and the exclusions are deliberate:
PhosphoSitePlus withholds any download right absent a written agreement, and
COSMIC forbids every licensee from using its data to train AI models.

Two standing rules hold regardless: restricted data is used for retrieval only
and never for training, and nothing is vendored into this repository.

`--literature` sends retrieved article text to a language model for inference.
Per-article licences in the open-access subset differ, so the report now prints
each article's own licence beside its claim and says plainly when one of them
forbids derivatives, which is a question a commercial user has to answer and an
academic user does not. Retention and training terms are your provider's rather
than this tool's. See [NOTICE.md](NOTICE.md) for every source, its licence and
who qualifies.

## Project layout

```
src/mutandis/
  notation.py    parsing and sequence verification; refuses rather than guesses
  uniprot.py     retrieval, feature-parsing rules, functional-site grouping
  structure.py   AlphaFold coordinates, pLDDT, heavy-atom distances
  conservation.py homologue retrieval and per-position constraint
  pathogenicity.py AlphaMissense via ProtVar, kept apart so it cannot lift
                 the tier of anything measured
  stability.py   FoldX's ddG via ProtVar, gated on the pLDDT it was computed
                 from and read against the force field's published error
  disorder.py    MobiDB: disordered regions, the binding elements inside them,
                 the binding mode, and the chemistry a substitution moves
  primers.py     reading-frame search and site-directed mutagenesis design
  chemistry.py   BLOSUM62, volumes, hydropathy — published constants
  literature.py  Europe PMC retrieval and quote-checked extraction — the only
                 module that calls a language model, and a leaf
  monitor.py     the watch: what was true, what is true now, and which of the
                 differences is worth telling a human about. Also a leaf
  evidence.py    ECO codes to evidence tiers; per-axis confidence
  assess.py      the four questions, answered separately, plus the bottom line
  report.py      markdown rendering; computes nothing
  sources.py     the licence registry the code enforces
  codon.py       the standard genetic code
app.py           web front end: two text boxes over the same assess call
requirements.txt for a hosted deployment of app.py
```

Nothing in `src/mutandis/` depends on a language model. That boundary is
enforced by layout rather than convention, because it is the one decision in the
project that would be hard to reverse later.
