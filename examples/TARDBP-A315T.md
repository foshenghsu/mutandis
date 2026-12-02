# TARDBP A315T - TAR DNA-binding protein 43

**Homo sapiens** | UniProt [Q13148](https://www.uniprot.org/uniprotkb/Q13148) (TADBP_HUMAN)

`p.Ala315Thr` - A315 to T in a 414-residue chain.

**This exact substitution is recorded in people.** That is strong evidence the residue matters and no evidence about how. Section 1 gives the curator's own words; the mechanism is still open.

**Bottom line.** Recorded in people. The record says the residue matters; it does not say by what mechanism.

## What this rests on

| Question | Evidence tier | Basis |
|---|---|---|
| Effect on function | observed in a population | UniProt records this exact substitution as a natural variant: "in ALS10; triggers mitochondrial DNA release in... |
| Structural effect | rule or model only | Structural call: probably neutral for the fold. |
| Effect on protein-protein interactions | observed in a population | the record for this exact substitution names an interaction effect: "in ALS10; triggers mitochondrial DNA rele... |
| Effect on post-translational modification | rule or model only | the substitution introduces T, which can carry phosphorylation, O-glycosylation. Whether it actually becomes m... |

There is no single overall score, and that is deliberate. The four rows rest on different evidence, and one number over them would let a well-supported structural call carry an unsupported claim about interactions.

## 1. Effect on function

**Evidence tier: observed** - this exact substitution is recorded in a population, often with a disease association. Strong evidence that the residue matters, and no evidence at all about the molecular mechanism.

- UniProt records this exact substitution as a natural variant: "in ALS10; triggers mitochondrial DNA release into the cytosol, which is then detected by CGAS, leading to activation of the cGAS-STING pathway and autoinflammation; slight reduction in interaction with PPIA/CYPA; dbSNP:rs80356726" (PMID:18288693, PMID:18372902, PMID:25678563, PMID:33031745)
- across 190 homologues in UniRef50_Q13148, spanning 131 organisms, the position is **invariant**: 190 of 190 carry A (100%, Shannon entropy 0.00 bits)

Read with:

- a variant record says the change is seen in a population, and often that it tracks with a disease. That is a genetic observation, not a measured molecular effect: it says the change matters, not how
- conservation here is a star alignment anchored on the query, not a curated multiple alignment, and it measures which organisms have been sequenced as much as it measures constraint. A residue can look invariant because the cluster is one genus sampled many times

## 2. Structural effect

**Evidence tier: predicted** - produced by a rule or a model with nothing measured behind it. Useful for ranking candidates, not for concluding anything about one of them.

- Structural call: probably neutral for the fold.
- the position sits in a low-confidence, probably flexible region
- the position is solvent-exposed (5 neighbours within 8 A), where most substitutions are structurally tolerated

Read with:

- pLDDT at this position is 41. Below 70 the local geometry is not reliable, and the region may be genuinely disordered, in which case substitutions here are often tolerated
- this is a rule-based call over published constants and model geometry, not a stability prediction. A ddG in kcal/mol needs ThermoMPNN or FoldX, which this version does not run

## 3. Effect on protein-protein interactions

**Evidence tier: observed** - this exact substitution is recorded in a population, often with a disease association. Strong evidence that the residue matters, and no evidence at all about the molecular mechanism.

- the record for this exact substitution names an interaction effect: "in ALS10; triggers mitochondrial DNA release into the cytosol, which is then detected by CGAS, leading to activation of the cGAS-STING pathway and autoinflammation; slight reduction in interaction with PPIA/CYPA; dbSNP:rs80356726"
- the position falls in residues 216-414, which the entry records as required for binding UBQLN2. That region is 199 residues wide, so it maps a requirement rather than an interface

Read with:

- that is a measured effect on the named partner only. It says nothing about the protein's other partners, and no interface geometry was computed to check whether the residue contacts them
- a region wider than 30 residues usually comes from truncation or deletion experiments. It says the protein needs that stretch to bind, not that this residue touches the partner

## 4. Effect on post-translational modification

**Evidence tier: predicted** - produced by a rule or a model with nothing measured behind it. Useful for ranking candidates, not for concluding anything about one of them.

- the substitution introduces T, which can carry phosphorylation, O-glycosylation. Whether it actually becomes modified depends on the surrounding motif and the enzymes present

Read with:

- a new modifiable residue is a hypothesis, not a finding. Treat it as something to check, not something the tool has established

## Chemistry of the substitution

- chemically moderate (BLOSUM62 +0)

These are published constants (BLOSUM62; Zamyatnin volumes; Kyte-Doolittle hydropathy), not predictions. They describe the swap, and on their own they say nothing about whether this protein tolerates it.

## Interaction surface of this protein

7 regions of this protein are annotated as involved in binding something; 6 of them are 30 residues or fewer.

```
...........####...........#....======#=======X==============
1                                                       414
```

`X` is position 315. `#` marks a narrow region, `=` a wide one, `.` unannotated. Each column covers several residues, so read it for position relative to the regions, not for residue boundaries.

| Residues | Width | Partner | Reading | Evidence | Here? |
|---|---|---|---|---|---|
| 216-414 | 199 | UBQLN2 | mapped requirement | experimental | **yes** |
| 79 | 1 | SUMO2 | plausible contact | structural |  |
| 84 | 1 | SUMO2 | plausible contact | structural |  |
| 95 | 1 | SUMO2 | plausible contact | structural |  |
| 102 | 1 | SUMO2 | plausible contact | structural |  |
| 181 | 1 | SUMO2 | plausible contact | structural |  |
| 263 | 1 | SUMO2 | plausible contact | structural |  |

**Position 315 falls in: 216-414 (199 residues).**

A region wider than 30 residues is read as a mapped requirement rather than an interface. Those annotations usually come from truncation or deletion experiments, which show the protein needs that stretch to bind without showing which residues make the contact. Treat a hit in a wide region as a reason to look, not as a finding.

UniProt's own description of this protein's partners:

> Homodimer (PubMed:20043239, PubMed:24464995). Homooligomer (via its N-terminal domain) (PubMed:28663553, PubMed:29438978). Interacts with BRDT (By similarity). Binds specifically to pyrimidine-rich motifs of TAR DNA and to single stranded TG repeated sequences. Binds to RNA, specifically to UG repeated sequences with a minimum of six contiguous repeats. Interacts with ATXN2; the interaction is RNA-dependent (PubMed:20740007). Interacts with MATR3 (PubMed:24686783). Interacts with UBQLN2 (PubMed:23541532). Interacts with HNRNPA2B1 (PubMed:19429692). Interacts with ZNF106 (By similarity). [...] (PMID:11470789, PMID:19429692, PMID:20043239, PMID:20740007, PMID:23541532, PMID:24464995)

## Evolutionary constraint

- Position 315 is **invariant**: 190 of 190 homologues carry A (100%)
- Shannon entropy at this position: **0.00 bits** (0 = every homologue identical, 4.32 = twenty residues equally likely)
- Cluster: UniRef50_Q13148, 649 members, 190 aligned here, 0 gapped, spanning 131 organisms
- No homologue carries T at this position

Thresholds for the label are a stated convention, not a prediction: invariant at 100%, highly conserved at 90%, conserved at 70%, variable below that.

This is a star alignment anchored on this protein, not a curated multiple alignment, and it reflects which organisms have been sequenced. Treat a small or taxonomically narrow cluster with suspicion.

## Structural context

- Model: AlphaFold DB, mean pLDDT 65.2 over 414 residues (https://alphafold.ebi.ac.uk/files/AF-Q13148-F1-model_v6.pdb)
- pLDDT at position 315: **40.9** (below the 70 cut-off)
- Burial: **exposed** (5 heavy-atom neighbours within 8 A of the side chain)
- UniProt secondary structure here: Beta strand
- No annotated catalytic or ligand-binding residue to measure against in this entry.

Distances are between nearest heavy atoms, not alpha carbons, so a long side chain reaching into a site is counted as close. Burial is a neighbour count, which is a coarse stand-in for a real solvent-accessibility calculation.

## Building it

No primers: no template was given. Primers are designed against the DNA actually in your tube, not against the native gene, so pass --template with your construct's sequence

Codons for T: `ACT`, `ACC`, `ACA`, `ACG`.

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

- Sequence pinned as `Q13148.1:8E09A1206FB4EF4A` (accession, sequence version, CRC64 checksum). A report generated against a different sequence version is not comparable with this one.
- mutandis 0.1.0, generated 2026-12-02 23:18 UTC.
- Data licences differ from this tool's licence. See NOTICE.md.
