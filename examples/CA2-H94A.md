# CA2 H94A - Carbonic anhydrase 2

**Homo sapiens** | UniProt [P00918](https://www.uniprot.org/uniprotkb/P00918) (CAH2_HUMAN) | EC 4.2.1.1

`p.His94Ala` - H94 to A in a 260-residue chain.

**The position is experimentally characterised, but this exact substitution is not.** Section 1 says what is known about the position; the step from there to this replacement is inference.

**Bottom line.** One of 3 residues contacting Zn(2+) (positions 94, 96, 119). Expect loss of binding, and read the other members before assuming this one is the sensitive one.

## What this rests on

| Question | Evidence tier | Basis |
|---|---|---|
| Effect on function | experimental, this protein | the position contacts a ligand: Binding site 94; ligand Zn(2+) (ChEBI:CHEBI:29105) |
| Structural effect | rule or model only | Structural call: disrupting. |
| Effect on protein-protein interactions | no evidence | declined |
| Effect on post-translational modification | no evidence | declined |

There is no single overall score, and that is deliberate. The four rows rest on different evidence, and one number over them would let a well-supported structural call carry an unsupported claim about interactions.

## 1. Effect on function

**Evidence tier: experimental** - experimentally established for this protein, but not for this substitution. The annotation is sound; the effect of changing it is not.

- the position contacts a ligand: Binding site 94; ligand Zn(2+) (ChEBI:CHEBI:29105)
- across 92 homologues in UniRef50_P00918, spanning 71 organisms, the position is **invariant**: 92 of 92 carry H (100%, Shannon entropy 0.00 bits)
- the residue is one of 3 contacting Zn(2+), at positions 94, 96, 119. The others are candidates for the same experiment, and may be more or less tolerant than this one
- other substitutions at this position have been measured: H94C/D/E/N/Q - Strongly reduced CO(2) hydrase and p-nitrophenyl acetate esterase activities, impaired stability of zinc binding. [PMID:8431430, PMID:9398308]

Read with:

- conservation here is a star alignment anchored on the query, not a curated multiple alignment, and it measures which organisms have been sequenced as much as it measures constraint. A residue can look invariant because the cluster is one genus sampled many times
- evidence that the position matters is not evidence that this particular replacement behaves like the one that was measured

## 2. Structural effect

**Evidence tier: predicted** - produced by a rule or a model with nothing measured behind it. Useful for ranking candidates, not for concluding anything about one of them.

- Structural call: disrupting.
- removes 65 A3 from a buried position, which tends to leave a cavity and destabilise the fold

Read with:

- this is a rule-based call over published constants and model geometry, not a stability prediction. A ddG in kcal/mol needs ThermoMPNN or FoldX, which this version does not run

## 3. Effect on protein-protein interactions

**Not assessed.** There was no evidence to work from.

- the entry describes partners for this protein but maps none of them to a region, so there is nothing to place this residue against. The partner description is quoted later in the report

## 4. Effect on post-translational modification

**Not assessed.** There was no evidence to work from.

- this position has an established role as binding site 94, and UniProt records no modification on it. Listing the modifications its residue type can carry in general would be noise, so nothing is reported here

## Chemistry of the substitution

- chemically moderate (BLOSUM62 -2)
- side chain 65 A3 smaller
- histidine is involved, whose charge depends on the local pKa
- markedly more hydrophobic (Kyte-Doolittle +5.0)

These are published constants (BLOSUM62; Zamyatnin volumes; Kyte-Doolittle hydropathy), not predictions. They describe the swap, and on their own they say nothing about whether this protein tolerates it.

## Interaction surface of this protein

**No interaction region is mapped on this protein**, although the entry does describe partners. Nothing can be said about whether position 94 is involved in any of them.

UniProt's own description of this protein's partners:

> Interacts with SLC4A4 (PubMed:14567693, PubMed:15218065). Interaction with SLC4A7 regulates SLC4A7 transporter activity (PubMed:14736710). Interacts with SLC26A6 isoform 4 (via C-terminus cytoplasmic domain) (PubMed:15990874) (PMID:14567693, PMID:14736710, PMID:15218065, PMID:15990874)

## Evolutionary constraint

- Position 94 is **invariant**: 92 of 92 homologues carry H (100%)
- Shannon entropy at this position: **0.00 bits** (0 = every homologue identical, 4.32 = twenty residues equally likely)
- Cluster: UniRef50_P00918, 130 members, 92 aligned here, 0 gapped, spanning 71 organisms
- No homologue carries A at this position

Thresholds for the label are a stated convention, not a prediction: invariant at 100%, highly conserved at 90%, conserved at 70%, variable below that.

This is a star alignment anchored on this protein, not a curated multiple alignment, and it reflects which organisms have been sequenced. Treat a small or taxonomically narrow cluster with suspicion.

## Structural context

- Model: AlphaFold DB, mean pLDDT 97.4 over 260 residues (https://alphafold.ebi.ac.uk/files/AF-P00918-F1-model_v6.pdb)
- pLDDT at position 94: **98.8** (usable)
- Burial: **buried** (26 heavy-atom neighbours within 8 A of the side chain)
- UniProt secondary structure here: Beta strand
- This position **is** an annotated functional site: Binding site 94; ligand Zn(2+) (ChEBI:CHEBI:29105)
- Next nearest annotated functional site: **2.9 A** to Binding site 119; ligand Zn(2+) (ChEBI:CHEBI:29105)

Distances are between nearest heavy atoms, not alpha carbons, so a long side chain reaching into a site is counted as close. Burial is a neighbour count, which is a coarse stand-in for a real solvent-accessibility calculation.

## Building it

Site-directed mutagenesis primers, QuikChange style, CAC to GCT at template base 301:

```
forward  5'-CCGCTTGATCCAGTTCGCTTTCCACTGGGGCTCCT-3'
reverse  5'-AGGAGCCCCAGTGGAAAGCGAACTGGATCAAGCGG-3'
```

- Length **35 nt**, GC **60%**, Tm **78.2 C**
- Tm is the Stratagene QuikChange formula, which the protocol's 78 C guideline is calibrated against. It will not match an oligo vendor's nearest-neighbour value.

Check before ordering:

- the protocol prefers primers that begin and end on G or C; this one runs C...T

Verify the construct by sequencing. The tool confirmed the template encodes this protein at this position, and nothing more.

Codons for A: `GCT`, `GCC`, `GCA`, `GCG`.

Which one to use depends on your **expression host**, not on this protein's own organism. Pick it from the host's usage table (CoCoPUTs). Kazusa is still the most-cited source and has been frozen since GenBank release 160.0 of 15 June 2007, so do not take frequencies from it.

## Not assessed

- **Stability in kcal/mol.** No ddG is reported. That number belongs to ThermoMPNN or FoldX, and inventing one would be worse than omitting it.
- **Deep mutational scanning.** No DMS-calibrated fitness estimate is computed. Conservation across homologues is reported instead, which is a weaker and differently biased signal.
- **Pathogenicity.** No clinical interpretation is offered. For human variants use ClinVar and a calibrated predictor; ProtVar already assembles both.
- **Interface energetics.** The interaction section says whether the residue is in or near an annotated region. It does not say what changing it costs the partner: that needs co-complex structures and SKEMPI-calibrated prediction, neither of which this version runs.
- **Splicing and mRNA effects.** Not modelled, including for synonymous changes.
- **The literature.** No publication search was run (pass --literature). UniProt's mutagenesis records are a shortcut that exists for some proteins and not others: in a thirteen-protein test, four had none at all, so their absence here means nothing.

## Sources

- The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. Nucleic Acids Res. doi:10.1093/nar/gkae1010
- Varadi M et al. AlphaFold Protein Structure Database in 2024. Nucleic Acids Res. doi:10.1093/nar/gkad1011

## Reproducibility

- Sequence pinned as `P00918.2:2EC2BB7548F10558` (accession, sequence version, CRC64 checksum). A report generated against a different sequence version is not comparable with this one.
- mutandis 0.1.0, generated 2026-12-02 23:18 UTC.
- Data licences differ from this tool's licence. See NOTICE.md.
