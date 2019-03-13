# RADinitio

**RADinitio** is  pipeline for the assessment of RADseq experiments via prospective and retrospective data simulation. Sequencing data is generated *de novo* for multiple individuals via a coalescent simulation under a user-defined demographic model using **msprime**. The genetic variants in each sample are simulated in a genomic context that can impact downstream generation of RAD loci and sequencing reads. The per-individual sequences then treated to an *in silico* RADseq library preparation. The components of the library are defined by the user, allowing for the exploration of parameters including restriction enzyme selection, insert size, sequencing coverage, and PCR duplicate distribution. **RADinitio** simulations can also be applied retrospectively by comparing and modelling sources of error in empirical datasets. The purpose of **RADinitio** is for researchers to fully explore possible variables in their data generation process to ensure that their protocol selection and library preparation is performed optimally, within the limitations of technical and experimental error.

## Installation

### Requirements

1. UNIX-like environment (Apple OS X, Linux, etc.)
2. Python 3.6 or greater
3. **msprime** ([Kelleher, et al. 2016](http://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1004842/ "Kelleher, et al. 2016"))
    1. [Installation](https://pypi.python.org/pypi/msprime/ "Installation")
    2. [User guide](https://msprime.readthedocs.io/en/stable// "User guide")

### Installation guide

**RADinitio** can be installed via the Python Package Index (PyPI) using the following command:

```sh
python3 -m pip install radinitio
```

Alternatively, the software can be downloaded from the [Catchen Lab](http://catchenlab.life.illinois.edu/#software "Catchen Lab") website. *Note: This is just a placeholder section. Needs to be updated once the software is hosted on the lab website.*

## Pipeline structure

**RADinitio** is designed as a series of independent functions that simulate different aspects of the RADseq library preparation process. The pipeline can be broken down into three main steps:

### Variant generation and processing

Variants are generated with **msprime** from an user-defined demographic. Independent simulations are run for different chromosomes present in an user-provided reference genome. The simulated variants are then projected against the reference genome to obtain the reference alleles, which are then converted into alternative alleles using an user-defined model.

### Extraction of RAD alleles

The reference genome is *in silico* digested to obtain a series of refence RAD loci. The positions of the refernce loci in the genome then used to filter the simulated variants for all samples to include only variants present in RAD loci, improving downstream performance. For each sample, we extract the RAD alleles-the reference RAD loci are modified to include the corresponding genetic variants for each sample. This process can alter a cutsite's sequence, resulting in a dropped allele for that sample.

### Simulate library enrichment and sequencing

Once extracted, the alleles for each sample are randomly sampled to obtain paired-end sequences for each allele template. The alleles are sampled with replacement, proportional to the desired sequencing coverage of the library. Each iteration of the sampling is treated as an independent sequence template that is truncated to a random lenth sampled from a simulated insert size distribution. A PCR duplicate distribution, generaed from an user defined model, can be applied to the sampling process, resulting in the duplicate sampling of unique template sequences. This process can also introduce random error to the sequence, simulating the generation of PCR errors. Finally, paired end sequence are generated from the each of each template, each with its own unique sequencing error.

The corresponding functions for each stage can be run independently. We do provide a wrapper script, `radinitio.py`, that calls the main `ri.simulate()` functions which runs the pipeline from start to finish.

## Running the pipeline

The simplest way to run **RADinitio** is via the `radinitio.py` wrapper. This script calls the main `ri.simulate()` function, which runs all the stages of the pipeline.

### Command line options

The program options are the following:

```sh
radinitio.py --genome path --chrom-list path --outdir dir --num-pop int --num-sam int --enz str --pcr-c int --threads int
```

#### Input/Output files

`-g`, `--genome` : Path to reference genome (fasta file)

`-l`, `--chrom-list` : File containing a subsample of chromosomes to simulate. Contains one chromosome id per line

`-o`, `--outdir` : Path to an output directory where all files will be written

#### Demographic model (simple island model)

`-p`, `--num-pop`: (*int*) Number of populations in the island model (default = 2)

`-s`, `--num-sam` : (*int*) Number of samples sampled from each population (default = 10)

#### Library preparation/sequencing

`-e`, `--enz` : Restriction enzyme (sbfI, pstI, ecoRI, bamHI, etc.) (default = 'sbfI')

`-c`, `--pcr-c` : (*int*) Number of PCR cycles (default = 0)

#### Other

`-t`, `--n-threads` : (*int*) Number of threads

### Example usage

```sh
radinitio.py --genome ./genome/reference.fa.gz --chrom-list ./genome/chrom.list --outdir ./simulations/ --num-pop 4 --num-sam 10 --enz sfbI --pcr-c 12 --threads 6
```

`reference.fa.gz` is a gzipped genome fasta file. **RADinitio** can simulate using both compressed and uncompressed fasta files.

`chrom.list` is contains a list with all the chromosome ids to simulate. Only the chromosomes on the list will be used as input for the simulations. This is important when working with highly fragmented assemblies or those with many small unplaced scaffolds. The structure of `chrom.list` is the following:

```sh
chrom_1
chrom_2
chrom_3
...
```

The `--outdir` is the output directory for the simulations. Inside it series of subdirectories and files will be generated (described bellow).

`--num-pop` and `--num-sam` contains the parameters of a simple **msprime** island demographic model. In this example, we are simulating 4 populations from which we sample 10 individuals each. More complex demographic parameters can be generated using additional **RADinitio** functions.

`--enz` is the main restriction enzyme used for generating a single-digest RADseq library, as described by the protocols by [Baird, et al. 2008](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0003376 "Baird, et al. 2008") and [Etter, et al. 2011](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0018561 "Etter, et al. 2011"). In this example, the restriction enzyme *SbfI* is used, but other enzymes such as *EcoRI*, *PstI*, *BamHI*, among others, are available. The simulated library will have an average insert size of 350bp (±35bp), 2x150bp paired end reads, and 20X sequencing coverage. Additional library parameters can be generated using additional **RADinitio** functions.

`pcr-c` defines a RAD library enriched using 12 cycles of PCR. The library has a 1:1 template molecules to sequenced reads ratio. More complex PCR parameters can be generated using additional **RADinitio** functions.

## Outputs

## Tutorial

*More complex tutorial working on `ri.simulate()` from the Python API*

```py
import radinitio as ri
import msprime
...
```