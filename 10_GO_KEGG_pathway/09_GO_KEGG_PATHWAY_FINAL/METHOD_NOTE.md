# Method note — GO/KEGG pathway support

Functional enrichment uses an over-representation framework rather than enrichment of only the final six TFs. Larger biologically relevant gene sets are tested, including WT waterlogging-responsive DEGs, WT-specific DEGs, genotype-by-treatment interaction genes, and candidate-associated co-expressed DEGs.

For GO, Sesamum indicum-specific Gene Ontology annotations are retrieved from UniProtKB using NCBI taxonomy ID 4182 and mapped through NCBI Gene IDs corresponding to the project's LOC identifiers. BP, MF, and CC are analyzed separately.

For KEGG, organism-specific annotations are retrieved from KEGG REST using organism code `sind`. For each annotation source, the statistical background is restricted to genes in the final expression universe that have an annotation in that source.

Enrichment is tested by one-sided Fisher's exact test and corrected using Benjamini-Hochberg FDR. FDR < 0.05 is the main significance threshold.

Candidate-associated genes are based on Spearman co-expression and are further restricted to genes with WT-specific / common-but-WT-stronger expression evidence or genotype-by-treatment interaction evidence. These associations are interpreted as pathway-support/co-expression evidence and not as direct regulatory interactions.
