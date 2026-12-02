# mutandis

Assess a single point mutation in any protein, and say plainly what is known,
what is inferred, and what the tool cannot tell you.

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

## Why it exists, and what it does not try to be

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

## What it answers

| Question | How |
|---|---|
| Does it change function? | UniProt `MUTAGEN` records for this exact substitution, `Natural variant` records, catalytic and ligand-site annotations, and distance to the nearest annotated site |
| Is the structural effect disrupting or neutral? | Stated rules over pLDDT, burial, secondary structure and published residue volumes — shown, not hidden |
| Does it affect protein-protein interactions? | Curator statements naming a partner. Declined when there are none, rather than guessed |
| Does it affect post-translational modification? | `MOD_RES` and glycosylation annotations at the position. Stays quiet where the residue's role is already established as something else |
| How do I build it? | Codons for the target residue, with the host-table caveat |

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

For `P04637 R175H` (TP53, Li-Fraumeni) the function tier is `observed` rather than
`experimental`, and the headline says why: the substitution is recorded in people,
which is strong evidence the residue matters and no evidence about how.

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
mutandis --sources                    # every data source and its licence
```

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
- **No conservation or deep-mutational-scan estimate.** A position invariant across
  all homologues is not flagged as such yet. This is the largest real gap.
- **No interface energetics.** Whether a residue lies in a protein-protein
  interface needs co-complex structures, which this version does not fetch.
- **No literature search.** UniProt's mutagenesis records are a shortcut that
  exists for some proteins and not others. In a thirteen-protein test, four had
  none at all — including every bacterial type III secretion protein tested — so
  their absence in a report means nothing. A real literature path is the next
  feature, not an optional extra.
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
never for training, and nothing is vendored into this repository. See
[NOTICE.md](NOTICE.md) for every source, its licence, and who qualifies.

## Project layout

```
src/mutandis/
  notation.py    parsing and sequence verification; refuses rather than guesses
  uniprot.py     retrieval and the feature-parsing rules
  structure.py   AlphaFold coordinates, pLDDT, heavy-atom distances
  chemistry.py   BLOSUM62, volumes, hydropathy — published constants
  evidence.py    ECO codes to evidence tiers; per-axis confidence
  assess.py      the four questions, answered separately
  report.py      markdown rendering; computes nothing
  sources.py     the licence registry the code enforces
  codon.py       the standard genetic code
```

Nothing in `src/mutandis/` depends on a language model. That boundary is enforced
by layout rather than convention, because it is the one decision in the project
that would be hard to reverse later.
