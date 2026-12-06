# Interpretation of sequence groups and outlet distribution

## DNA sequence groups

Among the values tested (k = 2–10), k = 5 gave the highest mean
silhouette score (0.817). The five groups contained 22, 17, 22, 22
and 17 isolates, respectively. G1–G5 are labels for DNA sequence
groups. Taxonomic interpretation was based on one representative
from each group.

## Distribution across outlets

| Outlet | G1 | G2 | G3 | G4 | G5 | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| outlet_01 | 1 | 0 | 3 | 2 | 9 | 15 |
| outlet_02 | 1 | 4 | 1 | 1 | 8 | 15 |
| outlet_03 | 4 | 0 | 6 | 2 | 0 | 12 |
| outlet_04 | 1 | 2 | 2 | 3 | 0 | 8 |
| outlet_05 | 5 | 2 | 5 | 3 | 0 | 15 |
| outlet_06 | 3 | 2 | 2 | 4 | 0 | 11 |
| outlet_07 | 3 | 4 | 0 | 5 | 0 | 12 |
| outlet_08 | 4 | 3 | 3 | 2 | 0 | 12 |
| **Total** | **22** | **17** | **22** | **22** | **17** | **100** |

G1 and G4 occurred in all eight outlets. G5 had the most restricted
distribution. All 17 G5 isolates came from outlets 01 and 02. Within
those outlets, G5 accounted for 9/15 isolates (60.0%) and 8/15
isolates (53.3%), respectively. None of the 70 isolates sampled
across the other six outlets belonged to G5.

## RpoB evidence

The rooted neighbour-joining tree contained five project representatives,
20 reference proteins and one outgroup. Distances were calculated over
1,042 alignment columns containing a standard amino acid in every
sequence. Branch support was not estimated.

The G1 representative did not form a pair with either Streptomyces
reference. G3 was sister to a branch containing Paenarthrobacter,
Arthrobacter and Renibacterium references. These placements leave the
genus assignments of G1 and G3 uncertain.

G2 grouped with the Bifidobacterium longum NCC2705 reference. The two
proteins had no differences across the 1,042 retained positions,
although their full-query BLASTP identity was 99.92%. G4 grouped with
Lactiplantibacillus plantarum WCFS1 and differed at one retained position.

G5 grouped with the Staphylococcus aureus Newman reference. Its RpoB
sequence matched the reference across the full query protein (100%
identity and 100% query coverage). This supports an S. aureus-like
RpoB assignment for the G5 representative. A single protein match
cannot establish strain identity or toxin production.

## Implications for the investigation

The distribution of G5 makes outlets 01 and 02 candidates for follow-up
in this fictional investigation. The G5 representative came from
outlet 02 because it had the lowest mean DNA distance to the other
members of its group. Its selection gives no additional evidence that
contamination originated at outlet 02.

The outlet counts describe the isolates in this dataset. They do not
estimate contamination rates among all meat products sold by the outlets.
Only one representative per group was searched against the protein
database. These data cannot establish a shared supplier, a direction
of transmission or a cause of illness.

## Files supporting this interpretation

- `results/sequence_groups/silhouette_by_k.csv`
- `results/sequence_groups/sample_groups.csv`
- `results/sequence_groups/outlet_by_group.csv`
- `results/references/selected_references.csv`
- `results/phylogeny/protein_p_distances.csv`
- `results/phylogeny/rpob_rooted.nwk`
- `results/phylogeny/tree_summary.txt`