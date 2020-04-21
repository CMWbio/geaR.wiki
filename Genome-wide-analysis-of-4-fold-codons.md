# Genome-wide analysis of 4-fold codons

Here we will carry out a Genome-wide analysis on VCF data from (white pupa paper). The goal of the analysis is to calculate nucleotide diversity for each 100kb window of the genome but only at 3rd positions of fold degenerate sites.
Obviously directory/file names will need to be changed for your analysis.

First we will need to convert the VCF data to GDS format. This is required to carry out the analysis but also has the added benefit of using much less disk space.

```
library(SeqArray)

vcfName <- "AllSitesDorsalis_filtered.vcf.gz"
gdsName <- "AllSitesDorsalis_filtered.gds"

seqVCF2GDS(vcf.fn = vcfName,
           parallel = 6, out.fn = gdsName,
           fmt.import = c("GT"), storage.option = "ZIP_RA")

```

We will then construct our 100kb windows for the analysis.

```
# we can use the fasta index to determine the scaffold lengths
df <- readr::read_tsv("GCF_000789215.1_ASM78921v2_genomic.fna.fai", col_names = FALSE)

contigMD <- tibble::data_frame(ID = df[[1]], length = df[[2]])


# Parameters
## we set a windowSize of 100kb, a stepSize of 0 and resolve across two cores.
loci <- windowMaker(contigMD, windowSize = 100000, stepSize = 0,  nCores = 2)

```
In order to only calculate nucleotide diversity at 3rd position of four fold degenerate codons we must first read in coding sequence from the GFF and index codons across the reference genome.

The codon index can be stored either on disk as an SQL database or in memory as a `GRangeList`. If you are on a low memory system use the SQL database, this will take a little longer though. 


```
cds <- makeFeatures("dorsalisAnnotation3.gff", longestIsoform = TRUE, nCores = 2, includeRange = gr) 

## The reference genome will need to be read in using the BioStrings package 
ref <- Biostrings::readDNAStringSet("references/GCF_000789215.1_ASM78921v2_genomic.fna")

## Because the genome was downloaded from NCBI we need to remove the excess metadata from the scaffold names
names(ref) <- gsub("\\.1.*", "\\.1", names(ref))

## We can now build the database, set the sqlDir argument to output to SQL
codonDB <- buildCodonDB(genome = ref, exons = cds)

```

Because the residues in the genome may be variant in the GDS we will now validate the 4 fold codons using the empirical genotypes.

```
# This will output a GRangeList containing all 4 fold degenerate codons
fourFold <- validate4FoldCodons(GDS, input = codonDB, pops = pops, nCores = 2)


```
We can now construct our final loci. These will be 100kb windows across the genome that only contain 3rd positions of four fold degenerate codons.

```
cdsLoci <- mergeLoci(x = loci, y = fourFold, overlap = "+", nCores = 2)


```

We then open the GDS and use the sample names to construct a dataframe containing our population metadata. 

```
# open a connection to the GDS
GDS <- seqOpen(gdsName, allow.duplicate = TRUE)

# use SeqArray to query the GDS for sample names
samples <- SeqArray::seqGetData(gdsfile = GDS, var.name = "sample.id")

# construct the population metadata with 8 samples belonging to 4 populations
pops <- tibble::data_frame(Sample = samples[c(1:6,9,10)], Population = c("dorsalis", "dorsalis", "tryoni", "tryoni", "hybrid", "hybrid", "oleae", "oleae"))

```

For this analysis we want to carry out a single task:

1. Calculate nucleotide diversity across each window

This will require us to construct two cogs:

* argCog: contains general arguments for the analysis
* divCog: contains arguments specific to the diversity module

```
# general arguments for the analysis
## we will run the analysis with two cores where indels are removed and windows must contain 50% of genotypes (50kb for a 100kb window)
argCog <- makeCog(analysisType = "args", ploidy = 2, nCores = 2, minSites = 0.5, pairwiseDeletion = TRUE, removeIndels = TRUE)

### set up diverstity analysis
divCog <- makeCog(analysisType = "diversityFULL", stats = "pi")


```

We can then construct the geaR object and run the analysis.

```
gearFourFold <- makeGear(loci, populations = pops, outgroup = "oleae", cogs = list(argCog, divCog))

gearFourFold <- analyzeGear(GDS, gear = gearFourFold)
```