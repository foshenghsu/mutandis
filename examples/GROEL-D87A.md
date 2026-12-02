# groEL D87A - Chaperonin GroEL

**Escherichia coli (strain K12)** | UniProt [P0A6F5](https://www.uniprot.org/uniprotkb/P0A6F5) (CH60_ECOLI) | EC 5.6.1.7

`p.Asp87Ala` - D87 to A in a 548-residue chain.

**The position is experimentally characterised, but this exact substitution is not.** Section 1 says what is known about the position; the step from there to this replacement is inference.

**Bottom line.** One of 6 residues contacting ATP (positions 30-33, 51, 87-91, 415, 479-481, 495). Expect loss of binding, and read the other members before assuming this one is the sensitive one.

## What this rests on

| Question | Evidence tier | Basis |
|---|---|---|
| Effect on function | experimental, this protein | the position contacts a ligand: Binding site 87-91; ligand ATP (ChEBI:CHEBI:30616) |
| Structural effect | rule or model only | Structural call: no rule fired either way. |
| Effect on protein-protein interactions | no evidence | declined |
| Effect on post-translational modification | no evidence | declined |

There is no single overall score, and that is deliberate. The four rows rest on different evidence, and one number over them would let a well-supported structural call carry an unsupported claim about interactions.

## 1. Effect on function

**Evidence tier: experimental** - experimentally established for this protein, but not for this substitution. The annotation is sound; the effect of changing it is not.

- the position contacts a ligand: Binding site 87-91; ligand ATP (ChEBI:CHEBI:30616)
- across 174 homologues in UniRef50_P0A6F5, spanning 154 organisms, the position is **invariant**: 174 of 174 carry D (100%, Shannon entropy 0.00 bits)
- the residue is one of 6 contacting ATP, at positions 30-33, 51, 87-91, 415, 479-481, 495. The others are candidates for the same experiment, and may be more or less tolerant than this one
- the side chain comes within 7.0 A of Binding site 495; ligand ATP (ChEBI:CHEBI:30616), putting it in the second shell of that site

Read with:

- conservation here is a star alignment anchored on the query, not a curated multiple alignment, and it measures which organisms have been sequenced as much as it measures constraint. A residue can look invariant because the cluster is one genus sampled many times

## 2. Structural effect

**Evidence tier: predicted** - produced by a rule or a model with nothing measured behind it. Useful for ranking candidates, not for concluding anything about one of them.

- Structural call: no rule fired either way.
- no rule in this version applies to the substitution, but the position measures: pLDDT 90; buried (31 neighbours within 8 A)

Read with:

- this is a rule-based call over published constants and model geometry, not a stability prediction. A ddG in kcal/mol needs ThermoMPNN or FoldX, which this version does not run

## 3. Effect on protein-protein interactions

**Not assessed.** There was no evidence to work from.

- the entry describes partners for this protein but maps none of them to a region, so there is nothing to place this residue against. The partner description is quoted later in the report

## 4. Effect on post-translational modification

**Not assessed.** There was no evidence to work from.

- this position has an established role as binding site 87, and UniProt records no modification on it. Listing the modifications its residue type can carry in general would be noise, so nothing is reported here

## Chemistry of the substitution

- chemically moderate (BLOSUM62 -2)
- removes a formal charge
- markedly more hydrophobic (Kyte-Doolittle +5.3)

These are published constants (BLOSUM62; Zamyatnin volumes; Kyte-Doolittle hydropathy), not predictions. They describe the swap, and on their own they say nothing about whether this protein tolerates it.

## Interaction surface of this protein

**No interaction region is mapped on this protein**, although the entry does describe partners. Nothing can be said about whether position 87 is involved in any of them.

UniProt's own description of this protein's partners:

> Forms a cylinder of 14 subunits composed of two heptameric rings stacked back-to-back (PubMed:1361169, PubMed:15327959, PubMed:7935790, PubMed:8846220, PubMed:9285585). Interacts with the co-chaperonin GroES (PubMed:1361169, PubMed:25174333, PubMed:7638600, PubMed:7638601, PubMed:8618836, PubMed:8663256, PubMed:9285585). Can form asymmetrical complexes, composed of one GroEL and one GroES, and symmetrical complexes, formed between one GroEL and two GroES oligomers (PubMed:1361169, PubMed:25174333, PubMed:7638600, PubMed:7638601, PubMed:8618836, PubMed:8663256). [...] (PMID:1361169, PMID:15327959, PMID:25174333, PMID:25912285, PMID:7638600, PMID:7638601)

## Evolutionary constraint

- Position 87 is **invariant**: 174 of 174 homologues carry D (100%)
- Shannon entropy at this position: **0.00 bits** (0 = every homologue identical, 4.32 = twenty residues equally likely)
- Cluster: UniRef50_P0A6F5, 24077 members, 174 aligned here, 0 gapped, spanning 154 organisms
- No homologue carries A at this position

Thresholds for the label are a stated convention, not a prediction: invariant at 100%, highly conserved at 90%, conserved at 70%, variable below that.

This is a star alignment anchored on this protein, not a curated multiple alignment, and it reflects which organisms have been sequenced. Treat a small or taxonomically narrow cluster with suspicion.

## Structural context

- Model: AlphaFold DB, mean pLDDT 90.8 over 548 residues (https://alphafold.ebi.ac.uk/files/AF-P0A6F5-F1-model_v6.pdb)
- pLDDT at position 87: **89.6** (usable)
- Burial: **buried** (31 heavy-atom neighbours within 8 A of the side chain)
- Nearest annotated functional site: **7.0 A** to Binding site 495; ligand ATP (ChEBI:CHEBI:30616)

Distances are between nearest heavy atoms, not alpha carbons, so a long side chain reaching into a site is counted as close. Burial is a neighbour count, which is a coarse stand-in for a real solvent-accessibility calculation.

## Building it

No primers: no template was given. Primers are designed against the DNA actually in your tube, not against the native gene, so pass --template with your construct's sequence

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

- Sequence pinned as `P0A6F5.2:CD3A0FB505F74AD1` (accession, sequence version, CRC64 checksum). A report generated against a different sequence version is not comparable with this one.
- mutandis 0.1.0, generated 2026-12-02 23:18 UTC.
- Data licences differ from this tool's licence. See NOTICE.md.
