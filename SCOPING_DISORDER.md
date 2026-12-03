# Scoping: mutations in disordered regions

Written 2026-12-03. Research and licence checks are done; nothing is built.

## The gap, stated honestly

Both of this tool's strongest signals fail in a disordered region, and they fail in
the direction that misleads.

**Conservation says "tolerated" when it means "fast-evolving".** Disordered regions
turn over quickly. A position with high Shannon entropy across the UniRef50 cluster
reads, in the current report, as a position the family does not care about. In an
intrinsically disordered region that inference is wrong often enough to be
dangerous: what is conserved there is frequently the *bulk character* of the
sequence, not the residue.

**Structure declines.** pLDDT below 70 makes the tool say the local geometry is
unreliable and stop. That is the correct thing to say about geometry, and it is also
exactly where a third of the human proteome lives.

So today the tool is quietest where a large part of disease biology happens. That is
the hole this feature fills, and it is a better reason to build it than "add a
disorder score".

## What is retrievable, all keyed on a UniProt accession

### MobiDB — one request, verified CC BY 4.0

`https://mobidb.org/api/download?acc=<ACC>&format=json`

Licence, quoted from <https://mobidb.org/about#license> on 2026-12-03: "MobiDB
content is licensed under the Creative Commons Attribution 4.0 International
License. You may share and adapt the content provided that appropriate credit is
given." That is the same tier as UniProt and AlphaFold, so it belongs in the default
source set rather than the restricted one.

Verified against P04637 (TP53), the fields that bear on a point mutation:

| Field | P04637 regions | What it answers |
|---|---|---|
| `curated-disorder-priority` | 1-96, 288-312, 351-393 | Is this residue disordered, on curated evidence |
| `prediction-disorder-mobidb_lite` | 50-96, 282-325, 351-393 | ... or only on prediction |
| `curated-lip-priority` | 1-93, 145-151, 304-324, 326-393 | Is it inside a curated **linear interacting peptide**: the part of the disorder that binds something |
| `curated-lip-disprot`, `curated-lip-elm`, and others | per source | Which curated resource said so |
| `prediction-lip-anchor` | 11-57, 106-115, ... | ANCHOR's prediction, where curation is silent |
| `derived-binding_mode_disorder_to_order-priority` | 294-318 | The region **folds** when it binds |
| `derived-binding_mode_disorder_to_disorder-priority` | 70-87 | The region stays disordered while bound |
| `prediction-polyampholyte-mobidb_lite_sub` | 282-299 | The region's chemistry is charge-driven |
| `prediction-proline_rich-mobidb_lite_sub` | 69-90 | ... or proline-driven |
| `prediction-positive_polyelectrolyte-mobidb_lite_sub` | 365-384 | ... or net-positive |
| `ptms` | names with the enzyme, e.g. "Phosphoserine; by CHEK2, CK1 and PLK3" | The switch, and who throws it |

DisProt, the main curated source inside those LIP fields, is itself CC BY 4.0
(<https://disprot.org/about>, checked 2026-12-03). ELM is **not**: it is already in
this repository's restricted list as non-commercial. MobiDB republishes
ELM-derived regions under its own licence, which is MobiDB's statement to make and
not ours, so `curated-lip-elm` should be reported with its source named rather than
merged silently into a single "curated" claim.

### UniProt — already retrieved, already parsed

The tool already pulls `Region` features. For P04637 they include `Region 50-96
Disordered` alongside `Region 319-360 Interaction with HIPK2` and `Region 374-393
Interaction with MORN3`. The named partner is what makes a downstream statement
possible at all, and it costs no new request.

### The substitution's own arithmetic — no new source, no licence

What a disordered region depends on can be computed from the sequence the tool
already holds: net charge per residue across the region, fraction of charged
residues, proline content, aromatic count, before and after the substitution.
The published framing is the Das-Pappu diagram of states; the arithmetic is ours and
is shown, not hidden, in keeping with how the structural rules are already reported.

## The three signals, and why they are different from each other

1. **Is the residue in the part that binds, and to whom?** MobiDB's curated LIP plus
   UniProt's named interaction region. Curated evidence, so it can carry a real tier.
2. **Does the substitution change the chemistry the region runs on?** MobiDB's
   flavour call says what kind of region it is; the local arithmetic says whether
   this particular swap moves it. A charge reversal inside a polyampholyte is a
   change. A Ser to Thr inside a proline-rich stretch almost certainly is not.
3. **Does it make or break a switch?** A PTM site inside disorder is regulatory, and
   UniProt names the enzyme, which is the downstream link.

The binding mode decides how to read signal 1. A region that folds on binding
behaves, locally, more like a domain: specific residues matter. A region that stays
disordered while bound is the opposite, and a single substitution there is far more
likely to be absorbed.

## What this must not claim

- **No pathogenicity score and no delta-delta-G.** The current literature is clear
  that general variant-effect predictors lose sensitivity in disorder, and the
  methods that beat them are preprints. Competing with AlphaMissense is not the job.
- **No phase-separation claim.** CD-CODE, the condensate knowledgebase, is CC BY-NC
  4.0, so it is a restricted source here, and delta-LLPS prediction is preprint-stage
  work. Out of scope for this version.
- **No molecular dynamics.**

## How it should land in the report

Not as a fifth axis. The four questions do not change; what changes is the basis on
which function, interactions and modification are answered when the position is
disordered. Concretely, pLDDT below 70 should stop being a dead end and start being
the trigger for a different set of rules, and the conservation section should say
plainly that entropy is a weak signal here rather than letting a reader take it as
permission.
