# In silico design and evaluation of CRISPR-Cas9 guide RNAs to knock out the ampicillin-resistance gene (AmpR) on the pBAD30 plasmid

*VARDAN BHARDWAJ  |  SRM UNIVERSITY / B.TECH BIOTECHNOLOGY SPECILISATION IN GENETIC ENGINEERING  |  29/12/2026

## Abstract

CRISPR-Cas9 guide RNAs are easy to list but hard to choose between. I used the 4,919 bp expression plasmid pBAD30 to ask which SpCas9 guides I would order to knock out its ampicillin-resistance gene, AmpR, and how much of that answer comes from the method rather than from the number of guides found. A Python pipeline searched both strands of the circular plasmid and found 603 Cas9 targets (one every 8.2 bp), of which 98 cut inside AmpR. Four filters (GC content, runs of four Ts, cut position and seed uniqueness) reduced these to 28 candidate guides. A control in which the plasmid was shuffled 30 times gave 613 targets on average, against 603 in the real sequence, showing that the raw target count carries no information and that the filters are the result. All 98 in-gene guides were matched exactly by the published tool CRISPOR; comparing its efficiency scores with my decisions showed that my position rule discards several highly scored guides while keeping some weak ones near the start of the gene. Relaxing the position rule changed the number of candidates (28 to 70) but not the top-ranked guides. I recommend five guides (cut positions at codons 20, 41, 50, 131 and 140) with predicted Doench '16 scores of 61 to 80. This is a computational study; no guide was tested experimentally.

## 1. Introduction

The CRISPR-Cas9 nuclease cuts DNA where a 20-nucleotide guide RNA matches the target and the target is immediately followed by a short motif called the protospacer-adjacent motif (PAM). For the commonly used Streptococcus pyogenes Cas9 (SpCas9) the PAM is NGG, where N is any base (Jinek et al., 2012). Cas9 cuts three bases upstream of the PAM, and the twelve PAM-proximal bases of the guide (the seed) are especially important for target recognition, so a seed that also occurs elsewhere in a genome can lead to off-target cutting.

Because NGG is only three letters long, it occurs about once in every eight positions of any DNA sequence once both strands are counted. Almost any gene therefore contains dozens of possible guides, and a long list of guides is not by itself a design. Choosing among them requires explicit decisions about guide chemistry, where in the gene to cut, and specificity, and each decision should be checked against an independent source.

pBAD30 is a small, well-characterised bacterial expression vector carrying the arabinose-inducible PBAD promoter (Guzman et al., 1995) and an ampicillin-resistance marker. Its small size (under 5 kb) makes the whole sequence easy to analyse. The aim of this project was to design guides to disrupt the resistance gene AmpR (bla), and to test, using a shuffled-sequence control and a comparison with a published design tool, how much of the result depends on the method. The project is entirely computational.

The structure of the project follows an idea set out in a social-media post by Vardhan Pol (@vardhan.bio), which proposed five small analyses on the same plasmid. The code, numbers and comparisons reported here are my own.

## 2. Methods

### 2.1 Sequence and target gene

The pBAD30 sequence (4,919 bp) was copied from the Addgene vector database as a FASTA file, and checked to contain only A, C, G and T. The AmpR open reading frame was located by its start (ATGAGTATTCAACATTTCCGTGTCGCC) and its stop codon, at bases 1881 to 2741 of the top strand: 861 bp, or 287 codons including the stop. The sequence length differs slightly from the 4,923 bp quoted in the source post, presumably because of a different database version.

### 2.2 Finding every Cas9 target

A target was defined as any 20 bases followed by NGG. The top strand and its reverse complement were both scanned. Because the plasmid is a circle, the first 22 bases of each strand were appended to its end so that targets crossing the origin of the sequence were not lost. The cut site was placed between bases 17 and 18 of the guide, and bottom-strand cut positions were converted back to top-strand coordinates. Code was written in Python using only the standard library.

### 2.3 Targets inside AmpR

A target was kept if its cut site lay within bases 1881 to 2741. For each, the codon number of the cut was calculated, so that cuts early in the gene could be distinguished from cuts near its end.

### 2.4 Filters

Four filters were applied, each of which is a design decision rather than a fact of nature.

- GC content between 40% and 70%. This is a widely used convention; guides with very low or very high GC content tend to perform less well.
- No run of four Ts in the guide. A run of Ts acts as a termination signal for RNA polymerase III, which is commonly used to express guide RNAs, so the guide would be truncated.
- Cut in the first half of the gene (codon 143 or earlier). A cut early in the open reading frame is more likely to produce a non-functional protein than a cut near the end. This is a judgement, not a rule.
- Seed uniqueness. The 12 bases next to the PAM, followed by NGG, must occur only once on the plasmid (both strands).

### 2.5 Seed length sweep

For seed lengths of 4, 5, 6, 8, 10, 12, 16 and 20 bases, I calculated the percentage of in-gene targets whose seed followed by NGG occurs exactly once on either strand of the plasmid.

### 2.6 Shuffle control

The plasmid sequence was shuffled 30 times (same bases, order destroyed, random seed fixed at 1), and the full target search was repeated on each shuffled sequence.

### 2.7 Comparison with CRISPOR

AmpR, together with 50 bp of plasmid on each side (bases 1831 to 2791), was submitted to CRISPOR version 5.2 (Concordet and Haeussler, 2018) with the 20 bp-NGG-SpCas9 option and an E. coli genome. The flanking sequence was added because CRISPOR could not compute efficiency scores for guides near the end of a sequence without it (it reported "NotEnoughFlankSeq" for the five guides nearest the start in a first run without flanks). The resulting table was matched to my guides by sequence. CRISPOR reports efficiency predictions (Doench '16, Rule Set 3, out-of-frame score), an off-target specificity score, and motif flags based on Graf et al. (2019). Four further guides in the flanking sequence were ignored.

### 2.8 Sensitivity of the position rule

The selection was repeated with the position cutoff moved from the first half of the gene to the first two-thirds, the first three-quarters, and no cutoff, keeping all other filters unchanged.

### 2.9 Software

Python 3 with matplotlib for the figures. Scripts and data are provided in the accompanying repository.

## 3. Results

### 3.1 From 603 targets to 28 guides

The scan found 603 Cas9 targets on the plasmid, one every 8.2 bp, close to the 1-in-8 expected from the probability of NGG on two strands. 98 of them cut inside AmpR. 28 passed all four filters (Figure 1).

![Figure 1. Targets found, targets cutting inside AmpR, and guides passing all filters.](figures/fig2_funnel.png)

*Figure 1. Targets found, targets cutting inside AmpR, and guides passing all filters.*

| Filter | Guides rejected (of 98) |
|---|---|
| GC content outside 40-70% | 21 |
| Run of four Ts | 8 |
| Cut in the back half of the gene | 56 |
| Seed repeated elsewhere | 0 |

A guide can fail more than one filter, so the rejections add up to more than 70. The position filter removed the most guides.

### 3.2 Seed uniqueness

| Seed length (bases) | 4 | 5 | 6 | 8 | 10 | 12 | 16 | 20 |
|---|---|---|---|---|---|---|---|---|
| Guides with a unique seed (%) | 8.2 | 49.0 | 87.8 | 99.0 | 100 | 100 | 100 | 100 |

![Figure 2. Percentage of in-gene targets with a unique seed, against seed length.](figures/fig3_seed_sweep.png)

*Figure 2. Percentage of in-gene targets with a unique seed, against seed length.*

Seeds shorter than 8 bases are often repeated, but from 10 bases upwards every seed on this plasmid is unique. At the 12 bases that Cas9 reads, the seed filter therefore removed no guides. A bacterial chromosome of about 4.6 Mb contains roughly a thousand times more sequence, so the same filter would be far more selective there.

### 3.3 Shuffle control

![Figure 3. Number of Cas9 targets in the real plasmid and in shuffled plasmids (mean of 30, error bar one standard deviation).](figures/fig4_shuffle_control.png)

*Figure 3. Number of Cas9 targets in the real plasmid and in shuffled plasmids (mean of 30, error bar one standard deviation).*

The shuffled plasmids contained on average 613 targets (standard deviation 21.1), against 603 in the real plasmid, a ratio of 0.983. The real count is within one standard deviation of the shuffled count. The number of Cas9 targets on a plasmid is therefore a property of its base composition and length, not a feature of the plasmid, and any claim based only on the number of guides found would carry no information.

### 3.4 Comparison with CRISPOR

CRISPOR listed 98 guides inside AmpR, identical in sequence to the 98 found by my scan. Of my 28 kept guides, 24 were marked acceptable (GrafOK), three carried a 'tt' flag and one a 'gcc' flag. Sixty-six of the 98 guides had no off-target site listed in the E. coli genome.

![Figure 4. Every guide inside AmpR: cut position against Doench '16 predicted efficiency. Blue, kept by my filters; grey, rejected. The dashed line marks the half-way position.](figures/fig1_position_vs_score.png)

*Figure 4. Every guide inside AmpR: cut position against Doench '16 predicted efficiency. Blue, kept by my filters; grey, rejected. The dashed line marks the half-way position.*

Comparing my decisions with CRISPOR's scores gave the following.

- Predicted efficiency barely differs between kept and rejected guides. Mean Doench '16 was 53.4 for the 28 kept and 51.6 for the 70 rejected; mean out-of-frame score was 64.6 and 65.5. Rule Set 3 medians were 15.5 and -10.5, but I did not rely on that scale.
- The position rule rejected some of the best-scoring guides. Guides cutting at codons 247, 261 and 262, among the highest scorers, had Doench '16 scores of 73 to 75 and were rejected only because they cut in the back half (one also had GC outside the accepted range).
- The position rule also kept weak guides. The five guides at codons 8 to 14 scored 59, 43, 36, 43 and 30, and three of them contain a run of six As. The guide TTTACTTTCACCAGCGTTTC scored 8 and carried a 'tt' flag.
- My GC range was stricter than CRISPOR's: 17 guides outside 40-70% GC were marked acceptable.
- CRISPOR's 'tt' flag appeared on 14 guides, more than my four-T filter (8). According to the CRISPOR manual, the Graf et al. flags mark short motifs near the end of the guide that predict very inefficient guides, so the two rules test different things.

### 3.5 Does the position rule change the answer?

| Position cutoff | Guides kept | Mean Doench '16 | Best Doench '16 | Guides marked GrafOK | Shortlist of 5 still kept |
|---|---|---|---|---|---|
| First half (used) | 28 | 53.4 | 80 | 24 | 5 of 5 |
| First two-thirds | 40 | 52.4 | 80 | 33 | 5 of 5 |
| First three-quarters | 46 | 52.0 | 80 | 36 | 5 of 5 |
| No cutoff | 70 | 52.6 | 80 | 59 | 5 of 5 |

The number of candidates depends strongly on the cutoff (28 to 70). The top guides do not: the three highest-scoring GrafOK guides, at codons 50, 131 and 140, are the same at the first-half, two-thirds and three-quarters cutoffs, and the five recommended guides remain in the candidate set in every case. Only when the cutoff is removed entirely do guides from codons 247 and 262 enter the top five.

### 3.6 Recommended guides

From the 28 guides that passed my filters I selected the five with high predicted efficiency (Doench '16 of 61 to 80) that CRISPOR marked GrafOK, avoiding the weak or flagged guides near the start of the gene.

| CRISPOR id | Guide (5'-3', PAM not shown) | Strand | Codon | GC % | Doench '16 | Rule Set 3 | Out-of-frame |
|---|---|---|---|---|---|---|---|
| 104rev | CTGGGTGAGCAAAAACAGGA | bottom | 20 | 50 | 66 | 56 | 64 |
| 176forw | GATCAGTTGGGTGCACGAGT | top | 41 | 55 | 61 | 66 | 72 |
| 203forw | ATCGAACTGGATCTCAACAG | top | 50 | 45 | 80 | 126 | 57 |
| 445forw | AACCATGAGTGATAACACTG | top | 131 | 40 | 76 | 106 | 57 |
| 473forw | TTACTTCTGACAACGATCGG | top | 140 | 45 | 67 | 46 | 58 |

These are computational predictions. Nothing here shows that any guide cuts in a cell.

## 4. Discussion

The central result is the control: a plasmid of 4.9 kb contains about 600 possible Cas9 targets whether or not it is a real plasmid, so the number of guides says nothing about the sequence. The substance of a design lies in the filters. In this project they reduced 603 targets to 28 and then to five, and each step was a decision that can be questioned.

Comparison with CRISPOR was useful in two ways. It independently confirmed the search stage, since all 98 in-gene guides were identical. It also exposed the weakest of my decisions. The position rule is biologically motivated, because a cut near the end of a gene may leave a protein that still works, but it cannot be tested by efficiency scores, which do not use position. It discarded several high-scoring guides, and it favoured guides at the start of the gene whose predicted efficiency is poor. Cutting early and cutting well are different properties.

The sensitivity analysis shows that this uncertainty does not undermine the recommendation. Widening the position window increases the number of candidates but leaves the highest-ranked guides unchanged. The recommendation is therefore not an artefact of one arbitrary threshold.

Two findings were less satisfying. First, the efficiency models do not clearly prefer my kept guides to my rejected ones, so the filters mainly removed guides that would fail on chemistry (extreme GC, T-runs) or position, and did not select for better predicted efficiency. Second, the seed filter had no effect at all on this small plasmid, as the seed sweep shows. It would matter on a genome, which is a reason to treat this project as a method demonstration, not a complete guide-design workflow.

## 5. Conclusion

A reproducible Python pipeline found 603 SpCas9 targets on pBAD30, 98 of them inside AmpR, and 28 that passed four design filters. A shuffled-sequence control showed that the target count is uninformative, and a comparison with CRISPOR confirmed the search and revealed the limits of the position rule. Five guides, cutting at codons 20, 41, 50, 131 and 140, are proposed as the best candidates by predicted efficiency, and this recommendation is stable when the position rule is relaxed.

## 6. Limitations and future work

- No experiment was done. All efficiency and specificity values are predictions from models trained on other data, and say nothing certain about performance on this plasmid.
- Off-target sites were searched against the E. coli chromosome by CRISPOR, not against the plasmid itself. The seed analysis covered the plasmid only.
- CRISPOR reported a specificity of -1.0 for 66 guides. Its manual describes a 0 to 100 score and does not mention -1. These are the same 66 guides with no off-target site listed, so I interpret -1 as 'not scored'; this is my reading, not CRISPOR's statement.
- Only SpCas9 (NGG) and one gene were analysed. Other nucleases and PAMs would give different candidate sets.
- Exact counts depend on implementation details such as where the cut is placed and what counts as the half-way point. The source post reports 605 targets and 29 guides; I found 603 and 28.
- Future work: test the five guides experimentally (for example by transforming E. coli carrying pBAD30 and scoring ampicillin sensitivity), compare additional design tools, and repeat the analysis on a larger genome where the seed filter is informative.

## Acknowledgements and tools

The project structure follows a post by Vardhan Pol (@vardhan.bio). Guide scoring used the CRISPOR web tool. An AI assistant (Claude, Anthropic) was used for explanations, code guidance, debugging and drafting; I ran the analysis and am responsible for the content. [Adjust this statement to your institution's rules on AI use.]

## References

- Concordet J-P, Haeussler M (2018). CRISPOR: intuitive guide selection for CRISPR/Cas9 genome editing experiments and screens. Nucleic Acids Research 46:W242-W245.
- Doench JG, et al. (2016). Optimized sgRNA design to maximize activity and minimize off-target effects of CRISPR-Cas9. Nature Biotechnology 34:184-191.
- Graf R, Li X, Chu VT, Rajewsky K (2019). sgRNA sequence motifs blocking efficient CRISPR/Cas9-mediated gene editing. Cell Reports 26:1098-1103.
- Guzman LM, Belin D, Carson MJ, Beckwith J (1995). Tight regulation, modulation, and high-level expression by vectors containing the arabinose PBAD promoter. Journal of Bacteriology 177:4121-4130.
- Haeussler M, et al. (2016). Evaluation of off-target and on-target scoring algorithms and integration into the guide RNA selection tool CRISPOR. Genome Biology 17:148.
- Jinek M, et al. (2012). A programmable dual-RNA-guided DNA endonuclease in adaptive bacterial immunity. Science 337:816-821.
- [Please check the citation details above against the original papers before submitting.]

## Appendix A. The 28 guides that passed all filters

| CRISPOR id | Guide (5'-3') | Strand | Codon | GC % | Doench '16 | Rule Set 3 | CRISPOR flag |
|---|---|---|---|---|---|---|---|
| 68rev | AAAAGGGAATAAGGGCGACA | bottom | 8 | 45 | 59 | 45 | GrafOK |
| 76rev | TGCCGCAAAAAAGGGAATAA | bottom | 11 | 40 | 43 | -50 | GrafOK |
| 77rev | ATGCCGCAAAAAAGGGAATA | bottom | 11 | 40 | 36 | -83 | GrafOK |
| 84rev | AGGCAAAATGCCGCAAAAAA | bottom | 14 | 40 | 43 | -104 | GrafOK |
| 85rev | AAGGCAAAATGCCGCAAAAA | bottom | 14 | 40 | 30 | -93 | GrafOK |
| 104rev | CTGGGTGAGCAAAAACAGGA | bottom | 20 | 50 | 66 | 56 | GrafOK |
| 108rev | GTTTCTGGGTGAGCAAAAAC | bottom | 22 | 45 | 47 | -31 | GrafOK |
| 122rev | TTACTTTCACCAGCGTTTCT | bottom | 26 | 40 | 31 | -116 | tt |
| 123rev | TTTACTTTCACCAGCGTTTC | bottom | 27 | 40 | 8 | -159 | tt |
| 175forw | AGATCAGTTGGGTGCACGAG | top | 41 | 55 | 57 | 22 | GrafOK |
| 176forw | GATCAGTTGGGTGCACGAGT | top | 41 | 55 | 61 | 66 | GrafOK |
| 190forw | ACGAGTGGGTTACATCGAAC | top | 46 | 50 | 53 | -21 | GrafOK |
| 203forw | ATCGAACTGGATCTCAACAG | top | 50 | 45 | 80 | 126 | GrafOK |
| 212rev | CTTCGGGGCGAAAACTCTCA | bottom | 56 | 55 | 54 | -64 | GrafOK |
| 227rev | TCATTGGAAAACGTTCTTCG | bottom | 61 | 40 | 66 | 37 | tt |
| 280forw | TAAAGTTCTGCTATGTGGCG | top | 76 | 45 | 55 | 21 | GrafOK |
| 289rev | CTCTTGCCCGGCGTCAACAC | bottom | 82 | 65 | 53 | 18 | GrafOK |
| 290rev | GCTCTTGCCCGGCGTCAACA | bottom | 82 | 65 | 56 | -10 | GrafOK |
| 302forw | GTATTATCCCGTGTTGACGC | top | 83 | 50 | 49 | 57 | GrafOK |
| 303forw | TATTATCCCGTGTTGACGCC | top | 84 | 50 | 57 | -5 | GrafOK |
| 301rev | GCGACCGAGTTGCTCTTGCC | bottom | 86 | 65 | 54 | -6 | gcc |
| 317forw | GACGCCGGGCAAGAGCAACT | top | 88 | 65 | 64 | 35 | GrafOK |
| 389forw | ACAGAAAAGCATCTTACGGA | top | 112 | 40 | 62 | 62 | GrafOK |
| 427rev | GGCCGCAGTGTTATCACTCA | bottom | 128 | 55 | 50 | -39 | GrafOK |
| 445forw | AACCATGAGTGATAACACTG | top | 131 | 40 | 76 | 106 | GrafOK |
| 448rev | GATCGTTGTCAGAAGTAAGT | bottom | 135 | 40 | 55 | 13 | GrafOK |
| 473forw | TTACTTCTGACAACGATCGG | top | 140 | 45 | 67 | 46 | GrafOK |
| 481forw | GACAACGATCGGAGGACCGA | top | 143 | 60 | 62 | 89 | GrafOK |

## Appendix B. Files and how to reproduce

- project.py: the pipeline (target search, filters, seed sweep, shuffle control).
- Figures.py: makes the four figures from my_vs_crispor_v2.csv.
- pBAD30.fasta, AmpR.fasta, AmpR_with_flanks.fasta: input sequences.
- my_guides.csv: the 28 guides that passed the filters.
- my_vs_crispor_v2.csv: all 98 in-gene guides with CRISPOR scores.
- To reproduce: pip install matplotlib; python project.py; python Figures.py.

