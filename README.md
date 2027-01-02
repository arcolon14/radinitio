# RADinitio

<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/images/radinitio_logo_dark.png">
    <img src="docs/images/radinitio_logo.png" alt="RADinitio logo" width="500">
  </picture>
</p>

**RADinitio** is a pipeline for the assessment of RADseq experiments via prospective and retrospective data simulation. Sequencing data is generated *de novo* from a population of individuals via a coalescent simulation under a user-defined demographic model using **msprime**. The genetic variants in each sample are simulated in a genomic context that can impact downstream generation of RAD loci and sequencing reads. The per-individual sequences are then treated to an *in silico* RADseq library preparation. The components of the library are defined by the user, allowing for the exploration of parameters including restriction enzyme selection, insert size, sequencing coverage, and PCR duplicate distribution (generated using the **decoratio** software). **RADinitio** simulations can also be applied retrospectively by comparing and modelling sources of error in empirical datasets. The purpose of **RADinitio** is for researchers to fully explore possible variables in their data generation process to ensure that their protocol selection and library preparation is performed optimally, within the limitations of technical and experimental error.

## Citation

If you use **RADinitio** in your work, please cite the [2021 *Mol Ecol Resour*](https://doi.org/10.1111/1755-0998.13163) manuscript:

> Rivera-Colon, AG, Rochette, NC, Catchen, JM. (2021) Simulation with RADinitio improves RADseq experimental design and sheds light on sources of missing data. *Mol Ecol Resour* 21: 363-378. <https://doi.org/10.1111/1755-0998.13163>

## Installation

**RADinitio** can be installed from the Python Package Index (PyPI) using:

```sh
python3 -m pip install radinitio
```

More information regarding this installation can be obtained at the **RADinitio** [PyPI Project page](https://pypi.org/project/radinitio/ "PyPI Project page").

Users can install **RADinitio** in their local Python directories using the `--user` flag:

```sh
python3 -m pip install radinitio --user
```

Alternatively, the software can be downloaded from the [Catchen Lab](http://catchenlab.life.illinois.edu/radinitio/ "Catchen Lab") website and installed using the following commands:

```sh
python3 -m pip install radinitio-version.tar.gz
```

Or for a local installation:

```sh
python3 -m pip install radinitio-version.tar.gz --user
```

For more information regarding the `pip` installation, please visit the [pip user-guide](https://pip.pypa.io/en/stable/user_guide/ "pip user-guide").

The **RADinitio** source code is available on [GitHub](https://github.com/arcolon14/radinitio "RADinitio GitHub repository").

### Requirements and dependencies

**RADinitio** requires Python 3.11 or higher.

**RADinitio** depends on the following non-default Python packages:

* `msprime` ([Kelleher et al. 2016](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1004842); [Baumdicker et al. 2022](https://doi.org/10.1093/genetics/iyab229); <https://tskit.dev/msprime/docs/latest/intro.html>)
* `tskit` ([Ralph et al. 2020](https://doi.org/10.1534/genetics.120.303253); <https://tskit.dev/tskit/docs/stable/>)
* `tszip` (<https://tskit.dev/tszip/docs/stable/>)
* `demes` ([Gower et al. 2022](https://doi.org/10.1093/genetics/iyac131); <https://popsim-consortium.github.io/demes-docs/latest/introduction.html>)
* `decoratio` ([Rochette et al. 2023](https://doi.org/10.1111/1755-0998.13800); <https://pypi.org/project/decoratio/>)
* `scipy` ([Virtanen et al. 2020](https://doi.org/10.1038/s41592-019-0686-2); <https://scipy.org/>)
* `numpy` ([Harris et al. 2020](https://doi.org/10.1038/s41586-020-2649-2); <https://numpy.org/>)

The `pip` installation, either from PyPI or from a downloaded file, also installs all these dependencies. The versions used in each run are reported in the `radinitio.log` file (see [Reproducible simulations](#reproducible-simulations)).

## RADinitio manual

A complete version of the **RADinitio** manual including instructions for installation, documentation of command line variables, description of output files, and a tutorial to run the pipeline can be found at the [**RADinitio** website](http://catchenlab.life.illinois.edu/radinitio/ "RADinitio website") (Note: needs to be updated to **RADinitio** v `1.2.0`).

## Pipeline structure

**RADinitio** is designed as a series of independent functions that simulate different aspects of the RADseq library preparation process. The pipeline can be broken down into three main steps:

### Variant generation and processing

Variants are generated with **msprime** from a user-defined demographic model. Independent simulations are run for different chromosomes/scaffolds present in a user-provided reference genome. The reference alleles are taken from the reference genome, and mutated into alternative alleles using a user-defined model. By default, **RADinitio** simulates an island model; however, users can simulate other [demographic models](#demographic-models), either with the `--demography` option or in the Python API.

### Extraction of RAD alleles

The reference genome is *in silico* digested to obtain a series of reference RAD loci. This can be done using a single or double enzyme digestion, for single- and double-digest RADseq, respectively. The positions of the reference loci in the genome are then used to filter the simulated variants for all samples to include only variants present in RAD loci, improving downstream performance. When RAD alleles are extracted, the reference RAD loci are modified to include the corresponding genetic variants for each sample. This process can alter a cutsite's sequence, resulting in a dropped allele for that sample.

### Simulate library enrichment and sequencing

Once extracted, the alleles for each sample are randomly sampled to obtain paired-end sequences for each allele template. The alleles are sampled with replacement, proportional to the desired sequencing coverage of the library. Each iteration of the sampling is treated as an independent sequence template that is truncated to a random length sampled from a simulated insert size distribution (or digested with a second enzyme, as is the case with ddRAD). An optional PCR duplicate distribution, as specified using the **decoratio** software, can be applied to the sampling process, resulting in the duplicate sampling of unique template sequences. This process can also introduce random error to the sequence, simulating the generation of PCR errors. Finally, paired end sequences are generated from each template, each with its own unique (simulated) sequencing error.

The corresponding functions for each stage can be run independently. We do provide a wrapper script, `radinitio`, that calls the top-level `radinitio.simulate()` function which runs the pipeline from start to finish. Advanced users can run the pipeline through the Python API, which allows them to define finer details of the demographic model and the library preparation process, and to run components of the pipeline independently.

## Command line interface

The simplest way to run **RADinitio** is to execute the module via the `radinitio` command line
wrapper, which (by default) calls the top-level `radinitio.simulate()` function, which runs all the stages of the
pipeline.

### Usage & options

The `radinitio` program options are the following:

```sh
radinitio --genome path --out-dir dir [pipeline-stage] [--chromosomes path] \
    [(demographic model options)] [(library options)] [(pcr options)] [(advanced options)]
```

#### Pipeline stages (these options are mutually exclusive)

`--simulate-all` : Run all the **RADinitio** stages (simulate a population, make a library, and sequence the library) (Default)

`--make-population` : Simulate and process variants. Produces genome-wide VCF.

`--make-library-seq` : Simulate and sequence a RAD library. Requires an existing `--make-population` run.

`--tally-rad-loci` : Calculate the number of kept RAD loci in the genome.

#### Required input/output

`-g`, `--genome` : (*str*) Path to reference genome (fasta file, may be gzipped). **Required**

`-o`, `--out-dir` : (*str*) Path to an output directory where all files will be written. It cannot have the results of a previous run. **Required**

#### Input genome options

`-l`, `--chromosomes` : (*str*) File containing the list of chromosomes (one per line) to simulate. (default = `None`)

`-i`, `--min-seq-len` : (*int*) Minimum length in bp required to load a sequence from the genome fasta. (default = 0)

#### Demographic model

`--demography` : (*str*) Demographic model: path to a file in **demes** format, or the name of an example (`bottleneck`, `founder`, `island`, `split`, or `stepping_stone`). See [Demographic models](#demographic-models). (default = `island`)

`--samples` : (*str*) Number of individuals sampled from specific populations, e.g., `main=10,founder=5`. Replaces `--n-seq-indv`. (default = `None`)

`--copy-demographies` : (*str*) Copy the example demographic models to this directory, and exit.

`-p`, `--n-pops`: (*int*) Number of populations (demes). Island model only. (default = 2)

`-n`, `--pop-eff-size` : (*float*) Effective population size of each simulated deme. Island model only. (default = 5000)

`-s`, `--n-seq-indv` : (*int*) Number of individuals sampled from each population. (default = 10)

#### Library preparation/sequencing

`-b`, `--library-type` : (*str*) Library type (sdRAD or ddRAD). (default = `sdRAD`)

`-e`, `--enz` : (*str*) Restriction enzyme (*SbfI*, *PstI*, *EcoRI*, *BamHI*, etc.). (default = `SbfI`)

`-d`, `--enz2` : (*str*) Second restriction enzyme for double digest (*MspI*, *MseI*, *AluI*, etc.). (default = `MspI`)

`-m`, `--insert-mean` : (*int*) Insert size mean in bp. (default = 350)

`-t`, `--insert-stdev` : (*int*) Insert size standard deviation in bp. (default = 37)

`-j`, `--min-insert` : (*int* or *None*) Minimum insert length in bp; overrides `insert-mean` and `insert-stdev`. (default = `None`)

`-x`, `--max-insert` : (*int* or *None*) Maximum insert length in bp; overrides `insert-mean` and `insert-stdev`. (default = `None`)

`-v`, `--coverage` : (*int*) Sequencing coverage. (default = 20)

`-r`, `--read-length` : (*int*) Sequence read length. (default = 150)

`-f`, `--read-out-fmt` : (*str*) Format for the output reads, FASTA or FASTQ. (default = `fasta`)

`--read-sam` : (*str*) Also save the true alignments of the reads, in SAM format, with the coordinates of the genome (`genome`), the RAD loci (`locus`), or one file for each (`both`). The reads are always saved. (default = `None`)

#### PCR model options

`-c`, `--pcr-model` : (*str*) PCR amplification model from **decoratio**. Available models are log-normal (`lognormal`), log-skew-normal (`logskewnormal`), inherited efficiency (`inheff`), and inherited efficiency beta (`inheffbeta`). If it is not selected, the model is `inheff` when there are PCR cycles. (default = `None`)

`-y`, `--pcr-cycles` : (*int*) Number of PCR cycles, for the `inheff` and `inheffbeta` models. There is no PCR with 0 cycles, unless a log-normal model is selected, since these do not use cycles. (default = `0`)

`--pcr-deco-ratio` : (*float*) **De**pth/**co**mplexity ratio.  (default = 0.1)

`--pcr-inheff-mean`: (*float*) Mean amplification factor for inherited efficiency amplification models (`inheff` and `inheffbeta`). (default = 0.7)

`--pcr-inheff-sd` : (*float*) Standard deviation for the amplification factor in the inherited efficiency amplification models (`inheff` and `inheffbeta`). (default = 0.1)

`--pcr-lognormal-sd`: (*float*) Standard deviation for log-normal (`lognormal`) and log-skew-normal amplification models (`logskewnormal`).  (default = 0.2)

`--pcr-lognormal-skew`: Skew for log-skew-normal (`logskewnormal`) amplification model.  (default = -1)

#### make-library-seq()-specific options

`--make-pop-sim-dir` : (*str*) Directory containing a previous `--make-population` run. Cannot be the same as `out-dir`.

#### Additional options

`--seed` : (*int*) Seed for the random number generators, an integer of 0 or larger. Runs with the same seed, inputs, and options produce the same results. If not provided, a random seed is chosen and reported in the log. (default = `None`)

`--cpus` : (*int*) Number of processes. Each one works on a different chromosome when simulating the variants, and on a different sample when making the alleles, the reads, and the SAM files. The results are the same with any number, but the memory needed increases. See [Using several processes](#using-several-processes). (default = `1`)

`-V,` `--version` : Print program version.

`-h`, `--help` : Display this help message.

#### Advanced options (can be left default for the large majority of cases)

`--genome-rec-rate` : (*float*) MsprimeOptions: Average per-base per-generation recombination rate for the whole genome. (default = 3e-8)

`--genome-mut-rate` : (*float*) MsprimeOptions: Average per-base per-generation mutation rate for the whole genome. (default = 7e-8)

`--pop-mig-rate` : (*float*) MsprimeOptions: Total per-population per-generation immigration rate. Island model only. (default = 0.001)

`--pop-growth-rate` : (*float*) MsprimeOptions: Population per-generation growth rate. Island model only. (default = 0.0)

`--lib-bar1-len` : (*int*) LibraryOptions: Length of the forward-read barcode in bp. (default = 5)

`--lib-bar2-len` : (*int*) LibraryOptions: Length of the reverse-read barcode in bp. (default = 0)

`--lib-5-error` : (*float*) LibraryOptions: Frequency of sequencing errors at the 5' end of the reads. (default = 0.001)

`--lib-3-error` : (*float*) LibraryOptions: Frequency of sequencing errors at the 3' end of the reads. (default = 0.01)

`--lib-min-dist` : (*int*)  LibraryOptions: Minimum distance between adjacent loci from different cutsites in bp. (default = 1000)

`--lib-base-len` : (*int*) LibraryOptions: Base length for reference locus extraction in bp. (default = 1000)

`--lib-max-prop-n` : (*float*) LibraryOptions: Maximum proportion of Ns that can be present in the reference locus sequence. (default = 0.1)

`--mut-indel-prob` : (*float*) MutationModel: Probability of indels, i.e., the proportion of the mutations that are indels. (default = 0.01)

`--mut-ins-del-ratio` : (*float*) MutationModel: Ratio of insertions to deletions. (default = 1.0)

`--mut-subs-model` : (*str*) MutationModel: Substitution Model, equal probability among all substitutions (`equal`), transitions are 2x more likely (`ts`), or transversions are 2x more likely (`tv`). (default = `equal`)

`--mut-kappa` : (*float*) MutationModel: Kappa of the substitution model, i.e., how much more likely a transition (A<>G, C<>T) is than each transversion. A value of 4 generates two transitions for each transversion. Replaces `--mut-subs-model`, in which kappa is 1 (`equal`), 2 (`ts`), or 0.5 (`tv`). (default = `None`)

`--sim-out-fmt` : (*str*) Format of the simulated variants of each chromosome: tree sequences (`trees`), which include the genealogies of the samples, or `vcf`. It does not change the other results. (default = `trees`)

`--pcr-pol-error` : (*float*) PCRDups: Probability of PCR errors, based on the error rate of the Phusion HF polymerase. (default = 4.4e-7)

## Examples

**NOTE:** The comments (`#`) in the following commands describe each option. Remove them before running the commands, since the shell does not accept comments after a `\`.

### Getting started

The simplest **RADinitio** simulation requires just the specification of a reference genome fasta (`--genome`) and an output directory (`--out-dir`). The reference sequence (`reference.fa.gz` in this example) is a fasta file containing the genomic sequences of one or more chromosomes/scaffolds. The reference sequences can be at a chromosome-level, or broken into smaller scaffold sequences. The file can be compressed (gzipped) or uncompressed.

Using the default parameters runs the whole simulation pipeline and generates all possible outputs (`--simulate-all`). This will simulate a standard island model for 2 populations, sequencing 10 individuals per population (20 total). The single-digest library will be made with the enzyme *SbfI*, using the default insert size distribution (mean 350 bp and stdev 37bp) and generating 2x150bp reads at 20x coverage.

```sh
radinitio --simulate-all \                 # Execute the complete pipeline (--simulate-all default)
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./simple-simulation/         # Path to output directory
```

### Controlling the input reference sequences

The `radinitio` command line options allow the user to control which sequences in the reference genome are used for the simulations, without the need to modify the input fasta file. The next example uses a chromosome list file (specified with `--chromosomes`). This file contains a list with the sequence IDs that the user wants to use for the simulation, one per line. The IDs in this file must be as they appear on the `reference.fa` (**NOTE**: without the "`>`", as this is part of the fasta header!). The file follows the following structure:

```sh
chr1
chr2
chr3
...
```

Only the sequences on the list will be used as input for the simulations. This is important when working with highly fragmented assemblies or those with many small unplaced scaffolds, allowing the user to simulate only over the chromosome-scale sequences, for example. If this option is not provided, **RADinitio** will simulate over all the sequences in the input fasta. The IDs must be the same as in the fasta (the first word of each header). **RADinitio** stops with an error if any of them are missing or repeated in the fasta.

Here we run the same default **RADinitio** simulation as before, but instead we provide a `chrom_list.txt` file containing the IDs of the target sequences of interest.

```sh
radinitio --simulate-all \                 # Execute the complete pipeline (--simulate-all default)
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./simple-simulation/ \       # Path to output directory
    --chromosomes ./genome/chrom_list.txt  # Path to the list of the target chromosomes
```

In addition to the use of `--chromosomes`, the input sequences can be filtered according to their length using the `--min-seq-len` option. The simulations will be performed only for sequences with at least the specified length. Here, we run the default **RADinitio** simulation, keeping only sequences larger than 1 Mbp.

```sh
radinitio --simulate-all \                 # Execute the complete pipeline (--simulate-all default)
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./simple-simulation/ \       # Path to output directory
    --min-seq-len 1000000                  # Only keep reference sequences larger than 1,000,000 bp
```

The `radinitio.log` file reports the number of sequences read from the reference genome fasta file, as well as those kept after selection/filtering. For example, here the reference genome contained 1,844 total sequences; however, we only selected 24 (e.g., 24 chromosomes) for downstream analysis.

```sh
Loading the genome...
    Read 1,844 sequences from the input FASTA.
    Loaded 24 chromosome/scaffold sequences.
```

### Modifying the library parameters

**RADinitio** allows the user to specify the parameters of their simulated RADseq library. By default, as done in the previous examples, the software simulates a single-digest RADseq (sdRAD) library, following the protocols published by [Baird et al. (2008)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0003376) and [Etter et al. (2011)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0018561). This library uses the *SbfI* restriction enzyme to generate a library with an insert size distribution with a mean length of 350bp (standard deviation 37bp), coverage of 20x, read length of 150bp (2x150bp paired-end), and no PCR amplification. The default simulation is equivalent to:

```sh
radinitio --simulate-all \                 # Execute the complete pipeline
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./simulations_sdRAD/ \       # Path to output directory
    --library-type sdRAD \                 # Simulate a single-digest library
    --enz SbfI \                           # Use the SbfI enzyme
    --insert-mean 350 \                    # Insert size mean of 350bp
    --insert-stdev 37 \                    # Insert size stdev of 37bp
    --coverage 20 \                        # Depth of coverage of 20x
    --read-length 150                      # Read length of 150bp (paired-end 2x150bp)
```

Instead, we can generate a library under completely different parameters. Here, we generate a double-digest RADseq (ddRAD) library, based on the [Peterson et al. (2012)](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0037135) protocol. This library uses the *PstI* restriction enzyme as the main (or rare) cutter and *MspI* as the secondary (or common) cutter. Instead of the default insert size distribution (which uses insert size mean and standard deviation), we are specifying a fixed insert size range of 225-475 bp. We are also sequencing this library using 2x100bp paired-end reads (instead of the default 150bp) at a higher coverage of 30x. Additionally, we are retaining only sequences larger than 10 Kbp for the simulations.

```sh
radinitio --simulate-all \                 # Execute the complete pipeline
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./simulations_ddRAD/ \       # Path to output directory
    --min-seq-len 10000 \                  # Only keep reference sequences larger than 10,000 bp
    --library-type ddRAD \                 # Simulate a double-digest library
    --enz PstI \                           # Use the PstI enzyme as the main (rare) cutter
    --enz2 MspI \                          # Use the MspI enzyme as the secondary (common) cutter
    --min-insert 225 \                     # Min insert size of 225 bp
    --max-insert 475 \                     # Max insert size of 475 bp
    --coverage 30 \                        # Depth of coverage of 30x
    --read-length 100                      # Read length of 100bp (paired-end 2x100bp)
```

More advanced parameters for the library preparation options are available in the command line options (e.g., `--lib-bar1-len` to specify the length of barcode sequences removed from the reads, or `--lib-5-error`/`--lib-3-error` to control sequencing errors). However, these options can be left default for the vast majority of simulations. Advanced users can additionally control these options in the `radinitio.LibraryOptions()` class in the Python API.

### PCR duplicates model

**RADinitio** can be used to simulate and study PCR duplicates, a common artifact in empirical RADseq libraries, which have wide-spread implications for allelic dropout and genotyping accuracy. For further details on the effects of PCR duplicates in RADseq libraries, see [Rochette et al. (2023)](https://doi.org/10.1111/1755-0998.13800), [Rivera-Colón et al. (2021)](https://doi.org/10.1111/1755-0998.13163), and [Rivera-Colón & Catchen (2022)](https://doi.org/10.1007/978-1-0716-2313-8_7#DOI).

The **RADinitio** pipeline can simulate a PCR model, which generates a distribution of PCR clone sizes and errors, which are then used when sampling sequencing reads. This model introduces both PCR duplicate reads and mutations in the sequencing reads, mimicking the error patterns seen in real-life RADseq libraries. The generation of this PCR model is off by default; however, the user can define the parameters of an amplification model from the `radinitio` wrapper command line options, or with the `radinitio.PCRDups()` class in the Python API.

By default, there are no PCR cycles, and the `radinitio.log` reports the following information:

```sh
PCR model options:
    PCR amplification model:   None (No PCR)
    PCR cycles:              0
    PCR duplicate rate:      0.00%
```

We see that there is no PCR amplification model (`None`), and no PCR cycles were applied. Thus, the PCR duplicate rate is 0% (i.e., each individual sequencing read was sampled from a unique template).

The simplest way to add PCR duplicates is to select the number of cycles, e.g., `--pcr-cycles 12`. This uses the `inheff` model, described below, with its default parameters.

The user can also choose and apply other PCR models to the downstream data. Since version `1.2.0`, **RADinitio** uses the PCR models described by the **decoratio** software ([Rochette et al. 2023](https://doi.org/10.1111/1755-0998.13800)). These PCR models are largely comprised of two steps: 1) an amplification model (which describes the amplification probability and noise applied over some number of PCR cycles) and 2) a depth/complexity ratio which describes how the sequenced reads are sampled from the pool of amplified molecules.

The different PCR models can be specified in `radinitio` using the `--pcr-model` flag. Two main types of models are available, each with two main variants (4 models total). First, the inherited efficiency models described in [Best. et al. (2015)](https://doi.org/10.1038/srep14629). When choosing `--pcr-model inheff` the user controls the amplification probability and noise by controlling the mean (`--pcr-inheff-mean`) and standard deviation (`--pcr-inheff-sd`) of a normal distribution defining the amplification probability of the virtual molecules across a number of PCR amplification cycles (`--pcr-cycles`). A related model, `inheffbeta`, uses a beta distribution for parametrization purposes instead of the normal distribution, and produces similar results. By default, `radinitio` uses 0.7 and 0.1 for the mean and standard deviation of these distributions, respectively.

The second class of amplification models defines the amplification probability based on a log-normal distribution. Both models (`lognormal` and `logskewnormal`) use the standard deviation of the distribution (specified with `--pcr-lognormal-sd`) as the main parameter controlling amplification probability and noise. The `logskewnormal` model uses the skew of the distribution (`--pcr-lognormal-skew`) as an additional parameter. For more information of these models and their specification please check the **decoratio** manuscript ([Rochette et al. 2023](https://doi.org/10.1111/1755-0998.13800)) and documentation (<https://bitbucket.org/rochette/decoratio/src/master/>).

In addition to the amplification model, the other (and more important parameter) controlling the PCR duplicate distribution is the **de**pth/**co**mplexity **ratio**. This value describes the ratio of sequenced molecules (the depth of coverage) to the molecular complexity (the number of unique molecules). In other words, if sequencing at 30x, but the complexity is 10 molecules, the library has a depth/complexity ratio of 3:1. This means that, while it is possible to sequence 30 reads, only 10 of them can have unique information and the remaining 20 reads will be duplicates. `radinitio` users can specify this ratio using the `--pcr-deco-ratio` option. Smaller values (<1) will generally reduce the rate of PCR duplicates seen in the simulated library. See [Rochette et al. (2023)](https://doi.org/10.1111/1755-0998.13800) for further information regarding the depth/complexity ratio.

#### Simulating libraries with low/moderate PCR duplicate rate

Using the models and parameters described above, `radinitio` users can simulate a RADseq library containing a low-to-moderate number of PCR duplicates. We are using the default library construction parameters (single-digest with *SbfI*, 20x coverage, 2x150bp reads, 350bp insert mean and 37bp insert stdev). Additionally, we are applying an inherited efficiency amplification model (`--pcr-model inheff`). The mean amplification probability is 45% (`--pcr-inheff-mean 0.45`) with a standard deviation of 20% (`--pcr-inheff-sd 0.2`) for 12 cycles of PCR (`--pcr-cycles 12`). This means that a DNA molecule would have a 45% chance of being amplified in each of the 12 PCR cycles. This distribution produces both lower and noisier amplification probabilities than the default inherited efficiency model (mean of 0.7 and stdev of 0.1). Finally, we are also setting the depth/complexity ratio to 1:10 (`--pcr-deco-ratio 0.10`).

```sh
radinitio --simulate-all \                 # Execute the complete pipeline
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./simulations_sdRAD/ \       # Path to output directory
    --library-type sdRAD \                 # Simulate a single-digest library
    --enz SbfI \                           # Use the SbfI enzyme
    --insert-mean 350 \                    # Insert size mean of 350bp
    --insert-stdev 37 \                    # Insert size stdev of 37bp
    --coverage 20 \                        # Depth of coverage of 20x
    --read-length 150 \                    # Read length of 150bp (paired-end 2x150bp)
    --pcr-model inheff \                   # Inherited efficiency amplification model
    --pcr-cycles 12 \                      # Amplify for 12 PCR cycles
    --pcr-inheff-mean 0.45 \               # Mean amplification of 45%
    --pcr-inheff-sd 0.2 \                  # Stdev amplification of 20%
    --pcr-deco-ratio 0.10                  # De/Co ratio of 1:10 or 0.1
```

After running this simulation, we can see the description of the PCR model on the `radinitio.log` file:

```sh
PCR model options:
    PCR amplification model: inheff:12:0.45:0.2
    PCR cycles:              12
    depth/complexity ratio:  0.1
    PCR duplicates rate:     17.441%
```

This PCR model generated a PCR duplicate rate of 17.4%. We can see a per-clone size breakdown of the frequency of these duplicates (i.e., the proportion of clones with a given number of duplicates) in the `sequenced_clone_distrib.tsv` file. Additionally, the log reports the parameters of the model, including the number of cycles, depth/complexity ratio, and the "model string". This "model string" (`inheff:12:0.45:0.2` in this example) is the definition of the model, as specified by **decoratio**. In this example, the string describes (in order, separated by ":"): 1) the selected model (`inheff`), number of PCR cycles (`12`), mean amplification probability (`0.45`), and the amplification probability standard deviation (`0.2`). Different models used by **RADinitio** have different specifications and model string. See the **decoratio** documentation for additional details on model specifications.

#### Simulating libraries with high PCR duplicate rates

**RADinitio** users can also change the PCR amplification models to simulate RADseq libraries with elevated duplicate rates. While this is something researchers want to avoid in their empirical libraries, experimenting with high PCR duplicates in simulations may be useful (e.g., to observe how the added noise affects the recovery and genotyping of loci and the reconstruction of biological information).

In this example, we repeat the general library construction process from above (single-digest with *SbfI*, 20x coverage, 2x150bp reads, 350bp insert mean); however, we modify the PCR parameters to 1) increase the noise of the inherited efficiency amplification model , and 2) drastically increase the depth/complexity ratio (from 0.1 to 10).

```sh
radinitio --simulate-all \                 # Execute the complete pipeline
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./simulations_sdRAD/ \       # Path to output directory
    --library-type sdRAD \                 # Simulate a single-digest library
    --enz SbfI \                           # Use the SbfI enzyme
    --insert-mean 350 \                    # Insert size mean of 350bp
    --insert-stdev 37 \                    # Insert size stdev of 37bp
    --coverage 20 \                        # Depth of coverage of 20x
    --read-length 150 \                    # Read length of 150bp (paired-end 2x150bp)
    --pcr-model inheff \                   # Inherited efficiency amplification model
    --pcr-cycles 12 \                      # Amplify for 12 PCR cycles
    --pcr-inheff-mean 0.25 \               # Mean amplification of 25%
    --pcr-inheff-sd 0.5 \                  # Stdev amplification of 50%
    --pcr-deco-ratio 10                    # De/Co ratio of 10:1 or 10
```

After completing the simulation, we evaluate the results provided in the `radinitio.log` file.

```sh
PCR model options:
    PCR amplification model: inheff:12:0.25:0.5
    PCR cycles:              12
    depth/complexity ratio:  10
    PCR duplicates rate:     94.018%
```

We obtain 94% PCR duplicates! Notice how we didn't change the number of PCR cycles, after all, the individual contribution of the number of cycles to PCR duplicate is negligible (see [Rochette et al. (2023)](https://doi.org/10.1111/1755-0998.13800)). This increase in PCR duplicates is mainly the product of the depth/complexity ratio, as we are sequencing 10x more reads than there are available molecules in the library. This is further exacerbated by the increased noisiness in the PCR amplification. While this is an extreme case, it provides an example of the behavior of the PCR models in **RADinitio** and provides useful guidelines for the monitoring of empirical RADseq experiments when elevated PCR duplicate rates are observed.

WARNING: Very noisy PCR amplification models can take a long time to run. Similarly, models with *very* extreme values can also fail due to several reasons. For example, if amplified clones reach very large sizes, they can trigger infinity-related errors when extracting the amplified clone size distribution.

### Changing the demographic model

The `radinitio` wrapper script simulates a population using an island model from **msprime** ([Kelleher et al. 2016](https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1004842); [Baumdicker et al. 2022](https://doi.org/10.1093/genetics/iyab229)). By default, this model simulates two populations, each with an effective population size (Ne) of 5,000 individuals. Ten individuals are sampled and sequenced per population, for a total of 20 individuals in the library.

The wrapper script allows the user to modify some parameters of this model. For example, the user can change the number of populations (`--n-pops`), the effective size of the populations (`--pop-eff-size`), and the number of sampled individuals per population (`--n-seq-indv`). Other parameters, e.g., controlling the migration rate (`--pop-mig-rate`), growth rate (`--pop-growth-rate`), and mutation rate (`--genome-mut-rate`), are available in the advanced options.

As an example, we can run a new simulation (running the whole pipeline with `--simulate-all`) simulating a new island model with 4 populations, each with an effective population size (Ne) of 2,500 individuals. We sampled 25 individuals per population, for a total of 100 sequenced individuals. We will also increase the total per-population, per-generation immigration rate between these populations to 2.5%. The library is generated with default parameters (e.g., single-digest with *SbfI*, coverage of 20x, read length of 150bp, insert distribution of 350bp, stdev 37bp, no PCR).

```sh
radinitio --simulate-all \                 # Execute the complete pipeline
    --genome ./genome/reference.fa.gz \    # Path to reference genome
    --out-dir ./sims_sdRAD_4pops/ \        # Path to output directory
    --n-pops 4 \                           # Number of populations in the island model
    --pop-eff-size 2500 \                  # Effective size (Ne) of the populations
    --n-seq-indv 25 \                      # Number of individuals to sequence per-population (100 total)
    --pop-mig-rate 0.025 \                 # Per generation immigration rate
    --library-type sdRAD \                 # Simulate a single-digest library
    --enz SbfI                             # Use the SbfI enzyme
```

The options above apply equally to all populations: they all have the same size, and exchange migrants at the same rate. Other models can be simulated with `--demography`, as described below.

#### Custom demographic models

The `--demography` option simulates any demographic model written in the [**demes** format](https://popsim-consortium.github.io/demes-spec-docs/main/introduction.html), a text file (YAML) that describes the size of the populations over time, splits, bottlenecks, admixture, and migration. **RADinitio** includes some examples:

| Name | Model |
|---|---|
| `island` | Two populations with migration between them (default) |
| `split` | Two populations that separated in the past, without migration |
| `bottleneck` | One population that became small for some time, and then recovered |
| `stepping_stone` | Four populations in a line, with migration between neighbors |
| `founder` | A small population founded from a large one, with one-way migration |

The examples can be used directly by their name:

```sh
radinitio --simulate-all \
    --genome ./genome/reference.fa.gz \
    --out-dir ./sims_founder/ \
    --demography founder \
    --samples main=10,founder=5 \
    --enz SbfI
```

Here, `--samples` defines the number of individuals sampled from each population. Populations that are not listed are not sampled. Without this option, `--n-seq-indv` individuals are sampled from every population that exists in the present.

To make your own model, copy the examples to a directory, modify one of them, and provide its path. Each file has comments describing what to change. The names of the sampled populations are part of the [sample IDs](#population-map), so they can only have letters and numbers, and up to 20 characters. The population sizes, times, and rates in the examples are only illustrative, and do not describe a real species. For more information on each one, see [Demographic models](#demographic-models).

```sh
radinitio --copy-demographies ./

radinitio --simulate-all \
    --genome ./genome/reference.fa.gz \
    --out-dir ./sims_my_model/ \
    --demography ./founder.yaml \
    --enz SbfI
```

The island model options (`--n-pops`, `--pop-eff-size`, `--pop-mig-rate`, and `--pop-growth-rate`) cannot be used with other models. **RADinitio** stops if the sampled populations are never connected in the past, by migration or by a shared ancestral population, since these simulations would never finish.

The `radinitio.log` file reports the nucleotide diversity (pi) of each population, and the Fst between them. These values can be compared against those of the species of interest to adjust the model:

```sh
Nucleotide diversity (pi) of the simulated populations:
    main: 0.00544
    founder: 0.00141
Fst between the simulated populations:
    main - founder: 0.5232
```

The model is also saved in the output directory (`demography.yaml`), and can be used in other runs with `--demography`.

In Python, `radinitio.PopulationOptions()` accepts any `msprime.Demography` object. See the [**msprime** documentation](https://tskit.dev/msprime/docs/latest/demography.html).

### Tallying RAD loci in the genome

The most common application of **RADinitio** is simulating an *in silico* digestion to estimate the number of RADseq loci in an experiment. This estimation is commonly used to estimate sequencing coverage and individuals in a library during experimental design (see section 2.3 in [Rivera-Colón & Catchen (2022)](https://doi.org/10.1007/978-1-0716-2313-8_7) for an example).

An estimation of the number of RADseq loci in a genome can be easily generated using the `--tally-rad-loci` option in the `radinitio` wrapper script. This option only identifies and filters the RADseq loci found in the genome based on the library properties, skipping the simulation of the population(s) and the generation of sequencing reads.

For example, here we tally the number of RADseq loci in the genome using the default library parameters (single-digest library with *SbfI*).

```sh
radinitio --tally-rad-loci \              # Execute just the tallying of loci
    --genome ./genome/reference.fa.gz \   # Path to reference genome
    --out-dir ./tally_sbfi_loci/ \        # Path to output directory
    --library-type sdRAD \                # Simulate a single-digest library
    --enz SbfI                            # Use the SbfI enzyme
```

The `radinitio.log` file will report the distribution of RAD loci found in the genome. In this case, based on the single-digest *SbfI* simulation we find the following information in the `radinitio.log` (for versions `1.2.0` or higher):

```sh
Extracting RAD loci...
    Found a total of 6,120 SbfI loci in the genome (use this number for coverage calculations).
    Removed 3 loci (0.0%) too close to the ends of the reference sequences.
    Removed 2 loci (0.0%) containing excess (>10.0%) of Ns in sequence.
    Removed 428 loci (7.0%) in close proximity (<1000bp) to another locus.
    Retained 5,687 loci (92.9%) for downstream analysis.

    See `./tally_sbfi_loci/ref_loci_vars/reference_rad_loci.stats.gz` for a detailed description of the per-cutsite position and status.
```

In this example, **RADinitio** found 6,120 *SbfI* loci in the genome. Since this is a single-digest library, this means 3,060 instances of the *SbfI* recognition sequence (`CCTGCA/GG`) were found in the genome. Each cutsite yields two loci: one in the negative and one in the positive DNA strand. The two loci originating from a single restriction enzyme cutsite are treated as separate objects and are independently filtered. As stated by the log, these 6k loci can be used to estimate sequencing coverage and number of pooled individuals in the real library.

However, not all loci are retained for downstream analysis. **RADinitio** filters certain loci based on the properties of the sequence. For example, here 3 loci are removed from the analysis as they are too close to the end of the sequence. This distance is equal to the base size of each reference locus. By default, this distance is 1Kbp, and can be controlled with the `--lib-base-len` advanced option. These loci are removed since it would not be possible to extract a complete sequence from the reference. Also, loci can be removed if their reference sequence contains an excess of uncalled bases (or `N`s), by default more than 10% (controlled with the `--lib-max-prop-n` advanced option). This prevents extracting loci spanning large gaps or regions with uncertain sequences. Loci with fewer `N`s are kept, and their `N`s are also present in the simulated alleles and reads.

More commonly, loci are removed due to their proximity to one another, as happened for 428 (or 7% of loci here). A locus is removed when it is under 1,000 bp (by default, controlled by `--lib-min-dist`) away from another locus originating from a different restriction enzyme cutsite. This filtering process serves two purposes: first, it mimics the real-life process of shearing efficiency during library preparation, where shearing efficiency decreases for smaller DNA molecules, reducing the chance of recovering a molecule of the right size. Secondly, it removes loci originating from tandemly duplicated and/or repetitive cutsites. Many of these loci would be overlapping with one another in a real RADseq library, and their enzymatic digestion and shearing would be impacted by their close proximity.

Lastly, the `reference_rad_loci.stats.gz` file (full path provided in the `radinitio.log`) provides a locus-by-locus description of the status of each loci. The file reports the ID for the sequence in which the locus is located (`#chrom_id`), the basepair coordinate in which the main cutsite was found (`cut_pos`), the direction of the tag (`tag_dir`) in the DNA strand, and the `status` of each locus. An individual locus can be kept for downstream analysis (`kept`) or removed for one of the reasons described above, e.g., too close to the end of the sequence (`rm_chrom_end`) or too close to an adjacent locus (`rm_too_close`).

```sh
#chrom_id  cut_pos  tag_dir  status
chr1       11811    neg      kept
chr1       11811    pos      kept
chr2       329      neg      rm_chrom_end
chr2       329      pos      kept
chr3       24972    neg      kept
chr3       24972    pos      kept
chr4       3940     neg      kept
chr4       3940     pos      kept
chr4       15514    neg      kept
chr4       15514    pos      kept
chr5       5137     neg      kept
chr5       5137     pos      kept
chr5       22829    neg      kept
chr5       22829    pos      rm_too_close
chr5       22954    neg      rm_too_close
chr5       22954    pos      kept
chr6       14834    neg      rm_excess_Ns
chr6       14834    pos      rm_excess_Ns
chr6       27346    neg      kept
chr6       27346    pos      kept
...
```

We can alter the properties of the simulated library to look at how the number of estimated loci changes. In this example, we will simulate a new single-digest library changing the restriction enzyme from the default *SbfI* (which was an 8-bp recognition sequence) to *EcoRI* (which has the 6-bp recognition sequence `G/AATTC`).

```sh
radinitio --tally-rad-loci \              # Execute just the tallying of loci
    --genome ./genome/reference.fa.gz \   # Path to reference genome
    --out-dir ./tally_ecoRI_loci/ \       # Path to output directory
    --library-type sdRAD \                # Simulate a single-digest library
    --enz EcoRI                           # Use the EcoRI enzyme
```

From this simulation we obtain:

```sh
Extracting RAD loci...
    Found a total of 25,836 EcoRI loci in the genome (use this number for coverage calculations).
    Removed 14 loci (0.0%) too close to the ends of the reference sequences.
    Removed 26 loci (0.1%) containing excess (>10.0%) of Ns in sequence.
    Removed 4,648 loci (18.0%) in close proximity (<1000bp) to another locus.
    Retained 21,148 loci (81.8%) for downstream analysis.
```

As expected, given the smaller restriction enzyme recognition sequence, we find far more *EcoRI* loci in the genome--25.8 thousand compared to the 6 thousand found with *SbfI*. When preparing an empirical library, the user would have to take into account how this order of magnitude difference in the number of loci would impact sequencing coverage and the number of samples in a library. Most importantly, we see how the increase in the number of loci impacts their filtering, as a higher proportion of loci are removed due to close proximity.

#### Tallying loci in ddRAD libraries

The identification of loci in single-digest RADseq libraries depends only on the distribution of the restriction enzyme recognition sequence in the genome. However, in ddRAD libraries the retained loci are impacted by the enzyme combination in addition to the insert size range (see Figure 4 in [Rivera-Colón et al. 2021](https://doi.org/10.1111/1755-0998.13163)). **RADinitio** allows users to simulate both the enzyme selection and insert size range when tallying loci from ddRAD libraries.

Here, we tally the number of loci in a ddRAD library generated using the *EcoRI* enzyme as the main cutter and *MseI* as the secondary (common) cutter. We are using the default insert size distribution (mean of 350bp and stdev of 37bp). This distribution corresponds to a minimum insert size of 276bp and a max insert size of 424bp (i.e., can also be specified with the `--min-insert`/`--max-insert` options).

```sh
radinitio --tally-rad-loci \             # Execute just the tallying of loci
    --genome ./genome/reference.fa.gz \  # Path to the reference genome
    --out-dir ./count_ddrad_loci/ \      # Path to output directory
    --library-type ddRAD \               # Simulate double-digest library
    --enz EcoRI \                        # Use the EcoRI enzyme as the main (rare) cutter
    --enz2 MseI \                        # Use the MseI enzyme as the secondary (common) cutter
    --min-insert 276 \                   # Minimum insert size of 276 bp
    --max-insert 424                     # Maximum insert size of 424 bp
```

After running this simulation we find:

```sh
Extracting RAD loci...
    Found a total of 16,064 EcoRI-MseI loci (insert size range: 276-424bp) in the genome (use this number for coverage calculations).
    Note: an additional 9,550 loci were found outside the target insert size range.
    Removed 4 loci (0.0%) too close to the ends of the reference sequences.
    Removed 11 loci (0.1%) containing excess (>10.0%) of Ns in sequence.
    Removed 2,898 loci (18.0%) in close proximity (<1000bp) to another locus.
    Retained 13,151 loci (81.9%) for downstream analysis.
```

As for the single-digest examples above, for ddRAD libraries the `radinitio.log` file reports a total number of loci found in the genome (16 thousand in this example) which can be used for coverage estimations. Similarly, the log reports the filter of loci due to proximity with other loci and/or to the edge of sequences. A key difference between the single- and double-digest simulations is that **RADinitio** reports the presence of additional ddRAD loci present outside the size range. The line starting with `Note` reports that, in addition to our 16 thousand loci, an additional 9,550 are found outside the 276-424bp size range. These loci are reported with the status of `rm_no_dd_cuts` in the `reference_rad_loci.stats.gz` file. By changing the size range, the user can determine the number of additional loci retained under different library conditions.

Here, we simulate the same library as before (ddRAD with *EcoRI* and *MseI*); however, we increase the size selection range by about 100bp (50bp in each direction), from 225bp to 475bp.

```sh
radinitio --tally-rad-loci \             # Execute just the tallying of loci
    --genome ./genome/reference.fa.gz \  # Path to the reference genome
    --out-dir ./count_ddrad_loci/ \      # Path to output directory
    --library-type ddRAD \               # Simulate double-digest library
    --enz EcoRI \                        # Use the EcoRI enzyme as the main (rare) cutter
    --enz2 MseI \                        # Use the MseI enzyme as the secondary (common) cutter
    --min-insert 225 \                   # Minimum insert size of 225 bp
    --max-insert 475                     # Maximum insert size of 475 bp
```

After simulating a ddRAD library with this increased insert size range we find:

```sh
Extracting RAD loci...
    Found a total of 20,465 EcoRI-MseI loci (insert size range: 225-475bp) in the genome (use this number for coverage calculations).
    Note: an additional 5,149 loci were found outside the target insert size range.
    Removed 4 loci (0.0%) too close to the ends of the reference sequences.
    Removed 11 loci (0.1%) containing excess (>10.0%) of Ns in sequence.
    Removed 3,667 loci (17.9%) in close proximity (<1000bp) to another locus.
    Retained 16,783 loci (82.0%) for downstream analysis.
```

The number of found loci increased from 16 thousand to over 20 thousand. The 100bp-increase in the insert size range led to about 4 thousand more loci being included in the library. We see that over 5 thousand more loci are still found outside the size range, and thus this parameter could be further optimized to recover more loci.

Note, however, that many of these loci might not be recoverable experimentally, e.g., too small to be feasibly sequenceable (if they are smaller than the desired read length) or larger than the capacity of the PCR and/or sequencer. Thus, the objective is not to recover all the available loci in the genome.

### Simulating a population and generating genomic variants

The `--make-population` option from the `radinitio` wrapper allows the user to run the initial stage of the **RADinitio** pipeline, simulating a population (an island model by default, or any other with `--demography`) and generating a genome-wide VCF with the simulated genetic variants. This mode is library agnostic, and does not extract RADseq loci nor generate sequencing reads. The purpose of this mode is to generate a fixed set of genetic variants that can then be processed under a variety of library configurations (see `--make-library-seq` example below).

In this example, we will run **RADinitio** under the `--make-population` mode. We will simulate an island model of 6 populations or demes, each with an effective population size of 10,000. We will sequence 25 individuals per population, or 150 individuals in total. Additionally, we will filter the input genome to only keep sequences larger than 1 Mbp.

```sh
radinitio --make-population \            # Simulate the population only
    --genome ./genome/reference.fa.gz \  # Path to the reference genome
    --min-seq-len 1000000 \              # Only keep reference sequences larger than 1,000,000 bp
    --out-dir ./mpop_p6_ne10k_n25/ \     # Path to output directory
    --n-pops 6 \                         # Simulate 6 populations
    --pop-eff-size 10000 \               # Each population has an Ne of 10,000
    --n-seq-indv 25                      # Sample 25 individuals per population
```

This mode will generate four main outputs (see description of outputs below):

1. An `msprime_variants/` directory with the raw simulated genealogies and variants for each individual sequence
2. A genome-wide VCF containing the combined sequences from all simulated chromosomes (`ref_loci_vars/ri_master.vcf.gz`)
3. A population map file (`popmap.tsv`) containing the ID of each individual and assignment to a given population.
4. The demographic model (`demography.yaml`), which can be used in other runs with `--demography`.

### Simulate a library from an existing population and variants

Using the `--make-library-seq` option from the `radinitio` wrapper, the user can generate an *in silico* RADseq library using an existing population simulation. Most commonly, this existing population will be the product of a `radinitio --make-population` run; however, `--make-library-seq` can also use variants from a custom simulation made by the user (e.g., with **msprime**, **stdpopsim**, or **SLiM**).

To run `radinitio` in the `--make-library-seq` pipeline stage, the user must provide a directory containing an existing population simulation (`--make-pop-sim-dir`). This directory must not be the same output directory for the run, and must contain a genome-wide master VCF as well as a population map, as described above for `--make-population`. The genome must be the same one used in the simulation, and all the selected sequences must have been simulated. Otherwise, the run stops with an error.

The variants of a custom simulation must be in a VCF named `ref_loci_vars/ri_master.vcf.gz`, inside the directory provided, next to the `popmap.tsv`. The reference alleles must match the genome, and all the samples must be diploid. VCFs from other programs are not fully supported: missing genotypes, symbolic alleles (e.g., `<DEL>`), and substitutions of several bases are not processed correctly.

Here, we take our previous simulation of 6 populations and 150 individuals and simulate a single-digest RADseq library. The library will have a mean insert size of 450 bp (stdev of 50bp), will be PCR amplified using a default inherited efficiency model for 9 cycles, and sequenced to 30x of coverage. The output of 2x100 bp reads will be exported in fastq format (`--read-out-fmt fastq`). We will additionally simulate over a specific set of chromosomes in the reference sequence.

```sh
radinitio --make-library-seq \                 # Simulate and sequence a library
    --genome ./genome/reference.fa.gz \        # Path to reference genome
    --chromosomes ./genome/chrom.list \        # Path to the list of the target chromosomes
    --out-dir ./SbfI_library/ \                # Path to the output directory
    --make-pop-sim-dir ./mpop_p6_ne10k_n25/ \  # Path to the previous `--make-population` run
    --library-type sdRAD \                     # Simulate single-digest library
    --enz SbfI \                               # Use the SbfI enzyme
    --insert-mean 450 \                        # Insert size mean of 450bp
    --insert-stdev 50 \                        # Insert size std deviation of 50bp
    --pcr-model inheff \                       # Inherited efficiency amplification model
    --pcr-cycles 9 \                           # Amplify for 9 PCR cycles
    --coverage 30 \                            # Sequence to 30x coverage
    --read-length 100 \                        # Read length of 100bp (2x100bp paired-end)
    --read-out-fmt fastq                       # Export reads in FASTQ format
```

Additionally, we will simulate a double-digest library over that same existing population. The ddRAD library will be generated with the *PstI* and *MspI* restriction enzymes, and size selected for a 250-450bp insert size range. The library will be PCR amplified using an inherited efficiency model for 9 cycles, and sequenced to 30x of coverage using 2x100bp reads, in fastq format. We will additionally simulate over a specific set of chromosomes in the reference sequence.

```sh
radinitio --make-library-seq \                 # Simulate and sequence a library
    --genome ./genome/reference.fa.gz \        # Path to reference genome
    --chromosomes ./genome/chrom.list \        # Path to the list of the target chromosomes
    --out-dir ./PstI-MspI_library/ \           # Path to the output directory
    --make-pop-sim-dir ./mpop_p6_ne10k_n25/ \  # Path to the previous `--make-population` run
    --library-type ddRAD \                     # Simulate double-digest library
    --enz PstI \                               # Use the PstI enzyme as the main (rare) cutter
    --enz2 MspI \                              # Use the MspI enzyme as the secondary (common) cutter
    --min-insert 250 \                         # Minimum insert size of 250 bp
    --max-insert 450 \                         # Maximum insert size of 450 bp
    --pcr-model inheff \                       # Inherited efficiency amplification model
    --pcr-cycles 9 \                           # Amplify for 9 PCR cycles
    --coverage 30 \                            # Sequence to 30x coverage
    --read-length 100 \                        # Read length of 100bp (2x100bp paired-end)
    --read-out-fmt fastq                       # Export reads in FASTQ format
```

### Reproducible simulations

By default, each **RADinitio** run uses a different random seed. The command and the seed are reported in the `radinitio.log` file:

```sh
Command: radinitio --simulate-all --genome ./genome/reference.fa.gz --chromosomes ./genome/chrom.list --out-dir ./simulations/

Random seed: 2718281828
```

To repeat a simulation, provide the same seed using `--seed`, along with the same inputs and options, and a different output directory:

```sh
radinitio --simulate-all \
    --genome ./genome/reference.fa.gz \
    --chromosomes ./genome/chrom.list \
    --out-dir ./simulations_repeat/ \
    --seed 2718281828
```

Results can differ between versions of **RADinitio** and its dependencies. These versions are also reported in the log, for example:

```sh
Dependency versions:
    python:                  3.11.18
    msprime:                 1.4.4
    tskit:                   1.0.3
    tszip:                   0.3.1
    demes:                   0.2.3
    decoratio:               1.0.5
    numpy:                   2.4.6
    scipy:                   1.17.1
```

### Using several processes

By default, **RADinitio** uses a single process. With the `--cpus` option, it simulates several chromosomes at the same time, and then works on several samples at the same time when making the alleles, the reads, and the SAM files:

```sh
radinitio --simulate-all \
    --genome ./genome/reference.fa.gz \
    --chromosomes ./genome/chrom.list \
    --out-dir ./simulations/ \
    --seed 2718281828 \
    --cpus 4
```

The results for a given seed are the same with any number of processes. There are never more processes than chromosomes or samples. Starting them takes a few seconds in each run, so they are more useful in large simulations. The total time is at least that of the longest chromosome.

The memory needed increases with the number of processes, mostly when simulating the chromosomes. With 10 samples and the default model, each process used about 340 MB for a chromosome of 4 Mb, and 570 MB for one of 12 Mb. From these, we estimate about 3 GB for a chromosome of 100 Mb. More samples, larger populations, and higher recombination rates need more. For large genomes, first try with a small number, e.g., `--cpus 2`, and check the memory used. If one of the processes stops unexpectedly, try again with fewer.

To use fewer processes for the chromosomes than for the samples, run the two parts separately, with [`--make-population`](#simulating-a-population-and-generating-genomic-variants) and [`--make-library-seq`](#simulate-a-library-from-an-existing-population-and-variants), each one with its own `--cpus`. In a server with a job scheduler, request the same number of CPUs for the job.

In Python, `simulate()`, `make_population()`, and `make_library_seq()` have the same option (`cpus=4`). Scripts that use more than one process must run their code inside `if __name__ == '__main__':`, since each new process imports the script:

```python
import radinitio

def main():
    radinitio.make_library_seq(..., cpus=4)

if __name__ == '__main__':
    main()
```

### Additional examples

#### How to generate a chromosome list file

The simplest way to generate a chromosome list file is to extract the sequence IDs from the desired fasta. The IDs must not begin with the "`>`" character as this is part of the fasta header convention and not part of the ID. This can be done by piping a few commands in Bash:

1. Open the gzipped file into the stream (`zcat`)
2. Select the lines starting with `>` (`grep`)
3. Remove any comments present after whitespace (`cut`)
4. Remove the `>` (`tr`)
5. Save to new file

```sh
# Create a chrom_list.tsv from all the sequences in the gzipped reference
zcat reference.fa.gz | grep '^>' | cut -f1 -d ' ' | tr -d '>' > chrom_list.tsv
```

The user can apply other filters to remove additional sequences.

Another way of generating a chromosome list file is by parsing the genomic index (`*.fai`) generated by `samtools faidx`. See [**SAMtools** documentation](http://www.htslib.org/doc/samtools-faidx.html) for additional options. From the gzipped fasta...

```sh
# Uncompress genome
gunzip reference.fa.gz
# Run samtools faidx
samtools faidx reference.fa
# Re-compress the genome
gzip reference.fa
```

The generated index follows the following structure (see [docs](http://www.htslib.org/doc/faidx.html)):

```sh
scaf1  37000     17         60  61
scaf2  60500     37651      60  61
chr1   37057500  99163      60  61
chr2   31613927  37774292   60  61
chr3   29895000  69915122   60  61
chr4   29166904  100308375  60  61
chr5   29222005  129961399  60  61
...
```

The first and second columns correspond to the sequence IDs (notice they don't have the "`>`") and lengths, respectively. We can generate a chromosome list by, for example, filtering the sequences by length. Here we filter the `fai` file to generate a chromosome list containing only sequences larger than 1Mbp using the program `awk`:

```sh
cat reference.fa.fai | awk '$2 > 1000000 {print $1}' > chrom_list.1mbp.tsv
```

## Demographic models

**TODO:** This section will describe the demographic models included in **RADinitio** in more detail: their parameters, when to use them, how to modify them, and the diversity (pi) and Fst expected from each one. For now, see [Custom demographic models](#custom-demographic-models) for how to use them, and the comments in each file, which can be copied with `--copy-demographies`.

### Island model (`island`)

TODO

### Population split (`split`)

TODO

### Bottleneck (`bottleneck`)

TODO

### Stepping stones (`stepping_stone`)

TODO

### Founder event (`founder`)

TODO

### Writing your own model

TODO

## Output directories

The outputs of a default `radinitio --simulate-all` run are:

```sh
$ ls *
output_directory:
demography.yaml  popmap.tsv  radinitio.log  sequenced_clone_distrib.tsv

output_directory/msprime_variants:
chr1.trees.tsz   chr7.trees.tsz   chr13.trees.tsz  chr19.trees.tsz
chr2.trees.tsz   chr8.trees.tsz   chr14.trees.tsz  chr20.trees.tsz
chr3.trees.tsz   chr9.trees.tsz   chr15.trees.tsz  chr21.trees.tsz
chr4.trees.tsz   chr10.trees.tsz  chr16.trees.tsz  chr22.trees.tsz
chr5.trees.tsz   chr11.trees.tsz  chr17.trees.tsz  chr23.trees.tsz
chr6.trees.tsz   chr12.trees.tsz  chr18.trees.tsz  chr24.trees.tsz

output_directory/rad_alleles:
ri_pop1_01.alleles.fa.gz    ri_pop2_01.alleles.fa.gz
ri_pop1_02.alleles.fa.gz    ri_pop2_02.alleles.fa.gz
ri_pop1_03.alleles.fa.gz    ri_pop2_03.alleles.fa.gz
ri_pop1_04.alleles.fa.gz    ri_pop2_04.alleles.fa.gz
ri_pop1_05.alleles.fa.gz    ri_pop2_05.alleles.fa.gz
ri_pop1_06.alleles.fa.gz    ri_pop2_06.alleles.fa.gz
ri_pop1_07.alleles.fa.gz    ri_pop2_07.alleles.fa.gz
ri_pop1_08.alleles.fa.gz    ri_pop2_08.alleles.fa.gz
ri_pop1_09.alleles.fa.gz    ri_pop2_09.alleles.fa.gz
ri_pop1_10.alleles.fa.gz    ri_pop2_10.alleles.fa.gz
dropped_alleles.tsv.gz      rad_loci.vcf.gz

output_directory/rad_reads:
ri_pop1_01.1.fa.gz  ri_pop1_08.1.fa.gz  ri_pop2_05.1.fa.gz
ri_pop1_01.2.fa.gz  ri_pop1_08.2.fa.gz  ri_pop2_05.2.fa.gz
ri_pop1_02.1.fa.gz  ri_pop1_09.1.fa.gz  ri_pop2_06.1.fa.gz
ri_pop1_02.2.fa.gz  ri_pop1_09.2.fa.gz  ri_pop2_06.2.fa.gz
ri_pop1_03.1.fa.gz  ri_pop1_10.1.fa.gz  ri_pop2_07.1.fa.gz
ri_pop1_03.2.fa.gz  ri_pop1_10.2.fa.gz  ri_pop2_07.2.fa.gz
ri_pop1_04.1.fa.gz  ri_pop2_01.1.fa.gz  ri_pop2_08.1.fa.gz
ri_pop1_04.2.fa.gz  ri_pop2_01.2.fa.gz  ri_pop2_08.2.fa.gz
ri_pop1_05.1.fa.gz  ri_pop2_02.1.fa.gz  ri_pop2_09.1.fa.gz
ri_pop1_05.2.fa.gz  ri_pop2_02.2.fa.gz  ri_pop2_09.2.fa.gz
ri_pop1_06.1.fa.gz  ri_pop2_03.1.fa.gz  ri_pop2_10.1.fa.gz
ri_pop1_06.2.fa.gz  ri_pop2_03.2.fa.gz  ri_pop2_10.2.fa.gz
ri_pop1_07.1.fa.gz  ri_pop2_04.1.fa.gz
ri_pop1_07.2.fa.gz  ri_pop2_04.2.fa.gz

output_directory/ref_loci_vars:
reference_rad_loci.fa.gz  reference_rad_loci.stats.gz  ri_master.vcf.gz
```

### Top level directory

The main (or top level) output directory of a `radinitio` simulation run. Contains four text files, in addition to several subdirectories described below.

#### Population Map

A population map file (`popmap.tsv`) containing the ID of each individual and assignment to a given population. The popmap file is a tab-delimited file, with sample IDs in the first column, and population IDs in the second column. The sample IDs have the format `ri_<population>_<number>`, e.g., `ri_pop1_01`. The numbers start from 1 in each population, and are padded with zeroes to the same length. These IDs are used in the variants (`ri_master.vcf.gz`), the names of the files, and the names of the alleles and reads.

```sh
ri_pop1_01<tab>pop1
ri_pop1_02     pop1
ri_pop1_03     pop1
...
ri_pop2_01     pop2
ri_pop2_02     pop2
ri_pop2_03     pop2
...
```

By default, the populations are named `pop1`, `pop2`, etc. With custom demographic models, they have the names in the model, e.g., `ri_founder_01`. Since these are part of the sample IDs, the names of sampled populations can only have letters (A-Z, without accents) and numbers, and up to 20 characters. Names that only differ in upper and lower case, e.g., `Lake` and `lake`, are not valid either.

In versions before 1.3.0, the sample IDs were `msp_00`, `msp_01`, etc., and the first population was `pop0`. Simulations from these versions can still be used with `--make-library-seq`.

This file can be edited before `--make-library-seq`, to sequence only some of the samples. Samples can be removed or reordered, but not renamed.

#### Demographic model

The demographic model of the simulation (`demography.yaml`), in **demes** format. It is not saved for models that this format cannot describe, such as an island model with a growth rate.

#### PCR clones distribution

The `sequenced_clone_distrib.tsv` contains information regarding the sequenced clone distribution. This distribution is the product of **decoratio**'s PCR model and is representative of the PCR duplicates observed in the simulated reads, if any. By default, no PCR cycles are enabled, thus the model returns:

```sh
clone_size  n_errors  clone_prob
0           0         0
1           0         1.0
1           1         0
```

In this distribution, 100% of reads originate from a sequenced clone of size 1 (a clone containing a single molecule) without any errors. Since there was no PCR amplification, the original template molecule is sampled and "sequenced". However, if PCR cycles are defined by the user using the PCR models more complex clones can be sampled, resulting in PCR duplicates.

```sh
clone_size  n_errors  clone_prob
0           0         0
1           0         0.722149
1           1         8.58233e-05
2           0         0.211999
2           1         3.77304e-05
2           2         1.25639e-05
3           0         0.0521028
3           1         1.10092e-05
3           2         5.04165e-06
3           3         1.72311e-06
...
```

Here, the `clone_size` describes the number of molecules in a clone. A clone size of *n* means that *n* molecules were sampled from a single clone. *n* copies of the same sequence will be saved as reads, with *n - 1* being PCR duplicates. Moreover, clones can also contain molecules with PCR error (`n_errors`). A clone of size *n* can contain up to *n* molecules with error. `clone_prob` is the probability of sampling a clone with given size and error properties, and describes the distribution of PCR duplicates and errors in the simulated data.

#### Log file

The `radinitio.log` file is generated in the top level output directory. It contains information about the **RADinitio** version, a time stamp of the current run, as well as information on the different stages of the program.

For example, these are the variants found in the loci, and the reads, of a small ddRAD simulation with 6 samples and 12 PCR cycles:

```sh
Filtering RAD variants...
    Found 135 of the 2,507 variants in the 54 retained loci (mean of 2.5 per locus).
        In the main cutsite, where they drop alleles: 0
    Loci without variants: 9 (16.67%)
...
Sequencing library...
    Sequenced 1,533 read pairs in 6 samples.
        PCR duplicates: 118 (7.70%)
        With PCR errors: 0 (0.00%)
    The average sample has 255.5 read pairs (range: 252 - 260).
```

The PCR duplicates are those in the reads, so their proportion is close to the expected `PCR duplicates rate`, which is reported with the PCR model options. The variants are those of all the samples in the population, even if only some of them are sequenced.

### Msprime variants directory

The `msprime_variants/` directory contains the genealogies and genetic variants simulated by **msprime** for each individual chromosome, as compressed [tree sequences](https://tskit.dev/tutorials/what_is.html). These include all the simulated variants, before some of them are removed from the genomic VCF. The files can be analyzed in Python with **tskit**, which is installed with **RADinitio**:

```python
import tszip

ts = tszip.load('output_directory/msprime_variants/chr1.trees.tsz')
ts.metadata['chromosome']            # Chromosome ID
ts.individual(0).metadata['name']    # Sample ID, e.g., ri_pop1_01
ts.diversity()                       # Nucleotide diversity
```

The files are compressed with [**tszip**](https://tskit.dev/tszip/docs/stable/), which is also installed with **RADinitio**. To use them with programs that only read `.trees` files, decompress them with `tszip -d chr1.trees.tsz`. The positions in these files start from 0, instead of 1 as in a VCF.

With `--sim-out-fmt vcf`, the directory has VCFs instead (e.g., `chr1.vcf.gz`), made with the [`write_vcf()`](https://tskit.dev/tskit/docs/stable/python-api.html#tskit.TreeSequence.write_vcf) function of **tskit**. These files do not have the genealogies. The ID of the chromosome is always `1`, the default of this function. Results are otherwise the same between the two formats.

### Reference loci/vars directory

The `ref_loci_vars/` directory contains the reference information for the simulated RAD loci as well as the genome-wide variants generated from the population simulation.

#### Genomic VCF

A genome-wide VCF containing the combined sequences from all simulated chromosomes (`ri_master.vcf.gz`). The variants simulated by **msprime** use the base of the reference genome as the reference allele, and there are no variants in regions with Ns. The alternative alleles follow a substitution model (specified with `--mut-subs-model` or `--mut-kappa`). A proportion of the variants (`--mut-indel-prob`) are indels. They are simulated separately over the same genealogies. When merging the VCFs, **RADinitio** removes the variants that are inside a deletion, or in the base after an indel. Both are defined in Python with `MutationModel()`.

Some substitutions have three or four alleles, e.g., a reference allele `A` and the alternative alleles `C,G`. They are less than 1% of the variants with the default mutation rate, and more common with higher rates. Some programs only support variants with two alleles. To select these variants, use `bcftools view -M2 ri_master.vcf.gz`.

#### Reference RAD loci

The reference loci file reports the sequence of all the reference loci present in the genome, i.e., the genomic sequence corresponding to the 1 Kbp spanning the extracted loci. These sequences are exported as a gzipped fasta file (`reference_rad_loci.fa.gz`).

```sh
>t0000n ref_pos=chr1:10818-11817
TGCAGGACTCTGTACAGCAGTTCACACACTTATACCTCCTGAGACGTGTTGTACATTTGTC...
>t0001p ref_pos=chr1:11814-12813
TGCAGGATCAGACCATTGTGTTGTTATTGAGAGCTAGCGTTAGCTCCACCTCAAACCGGTA...
>t0002p ref_pos=chr2:332-1331
TGCAGGGAGGGTGGGAGAACTTTCTCCGTTAACAAAAAATGAGGCTCCGTCTCTGTGATTC...
>t0003n ref_pos=chr3:23979-24978
TGCAGGTCAGTGAACTCACCCCCACTGCAGGCGTCCTCTGGACTGAACCAACAGAAGCTGG...
>t0004n ref_pos=chr3:24974-25973
TGCAGGCGATCCAGTCCACAGACCGGCTACCTGGATCATGCCGACGTCCGACAGTGTCTCC...
```

The sequence IDs of each locus are composed of `t` for "true locus", number representing the ordering of the cutsite in the genome (e.g., `0000` for the first cutsite on position 11,811 of chr1), and either `n` or `p` to denote loci in the negative and positive strand, respectively. The fasta header also provides the coordinates of the locus sequence in the reference. Note that loci from the negative strand have been reverse complemented, with the restriction enzyme overhang present at the 5' of the sequence.

#### Locus Status

The `reference_rad_loci.stats.gz` file provides a locus-by-locus description of the status of each loci. The file reports the ID for the sequence in which the locus is located (`#chrom_id`), the basepair coordinate in which the main cutsite was found (`cut_pos`), the direction of the tag (`tag_dir`) in the DNA strand, and the `status` of each locus. An individual locus can be kept for downstream analysis (`kept`) or removed for one of the reasons described above, e.g., too close to the end of the sequence (`rm_chrom_end`) or too close to an adjacent locus (`rm_too_close`), or with too many Ns (`rm_excess_Ns`). When simulating ddRAD libraries, the file will also report loci without secondary cutsites in the insert size range (`rm_no_dd_cuts`).

```sh
#chrom_id  cut_pos  tag_dir  status
chr1       11811    neg      kept
chr1       11811    pos      kept
chr2       329      neg      rm_chrom_end
chr2       329      pos      kept
chr3       24972    neg      kept
chr3       24972    pos      kept
chr4       3940     neg      kept
chr4       3940     pos      kept
chr4       15514    neg      kept
chr4       15514    pos      kept
chr5       5137     neg      kept
chr5       5137     pos      kept
chr5       22829    neg      kept
chr5       22829    pos      rm_too_close
chr5       22954    neg      rm_too_close
chr5       22954    pos      kept
chr6       14834    neg      rm_excess_Ns
chr6       14834    pos      rm_excess_Ns
chr6       27346    neg      kept
chr6       27346    pos      kept
...
```

### RAD alleles

The `rad_alleles/` directory contains per-individual gzipped fasta files containing the RAD alleles for each simulated sample. For each allele, the fasta headers contain the following information:

```sh
>reference_locus_id:sample_id:allele_i cig=cigar
```

Here, `reference_locus_id` refers to the original reference locus from which the allele was generated. `sample_id` is the sample ID in the population map, and `allele_i` refers to the allele number (`a1` or `a2` in diploid individuals).

`cigar` is the alignment of the allele to its reference locus, in the direction of the locus (i.e., starting from the cutsite). The operations are:

* `M`: bases present in both, either the same or with a substitution.
* `D`: bases of the reference locus that are deleted in the allele.
* `I`: bases inserted in the allele.

For example, `300M2D698M` has a deletion of two bases after the first 300. `M` and `D` always add up to the length of the reference locus, and `M` and `I` to the length of the allele.

```sh
>t0n:ri_pop1_01:a1 cig=1000M
TGCAGGCACGCAAGCGGCTCTAGGGATTCCTTGAGAGGAAAAATGCAACGCTGGTTTAACG...
>t0n:ri_pop1_01:a2 cig=1000M
TGCAGGCACGCAAGCGGCTCTAGGGATTCCTTGAGAGGAAAAATGCAACGCTGGTTTAACG...
>t1p:ri_pop1_01:a1 cig=1000M
TGCAGGGGCCCCCGCACCACACGTTGGGAACCCCTGATTGACCAGAAACATATTAAAGTTG...
>t1p:ri_pop1_01:a2 cig=1000M
TGCAGGGGCCCCCGCACCACACGTTGGGAACCCCTGATTGACCACAAACATATTAAAGTTG...
```

#### Dropped alleles

Some alleles are not sequenced because of variants in the cutsites (allele dropout). An allele is dropped if a variant alters its main cutsite or, in ddRAD libraries, if it loses its second cutsite. The `dropped_alleles.tsv.gz` file has one row for each allele of each locus, and one column for each sample, with one of these values:

* `0`: the allele is kept.
* `1`: the allele is dropped because its main cutsite is altered.
* `2`: the allele is dropped because it does not have any second cutsites in the insert size range (only in ddRAD libraries). A variant can alter the second cutsite, and indels can also move it out of the range.

An allele with both problems has a `1`.

```sh
locus  allele  ri_pop1_01  ri_pop1_02  ri_pop1_03
t00n   a1      0           1           0
t00n   a2      0           0           2
t00p   a1      0           1           0
```

The `radinitio.log` file has a summary of this table. To get the number of dropped alleles of each sample and each locus in Python, use `summarize_dropped_alleles()`:

```python
import radinitio

samples, loci = radinitio.summarize_dropped_alleles('output_directory/rad_alleles/dropped_alleles.tsv.gz')
samples['ri_pop1_01']
# {'alleles': 702, 'dropped': 31, 'main_cutsite': 20, 'second_cutsite': 11, 'loci_one_allele': 15, 'loci_missing': 8}
loci['t00n']
# {'alleles': 40, 'dropped': 3, 'main_cutsite': 3, 'second_cutsite': 0, 'samples_one_allele': 3, 'samples_missing': 0}
```

* `alleles` and `dropped`: the total number of alleles, and how many of them are dropped.
* `main_cutsite` and `second_cutsite`: the number of alleles dropped for each reason.
* `loci_one_allele` (or `samples_one_allele`): the sample only has one of its two alleles in these loci, so it looks homozygous.
* `loci_missing` (or `samples_missing`): the sample does not have any alleles in these loci.

To find which alleles were dropped in one sample, use `get_sample_dropped_alleles()` with its ID. It returns the loci with any dropped alleles, and the cutsite that each allele lost:

```python
dropped = radinitio.get_sample_dropped_alleles('output_directory/rad_alleles/dropped_alleles.tsv.gz', 'ri_pop1_01')
dropped['t00n']
# {'a1': 'main_cutsite', 'a2': 'kept'}
```

If you use **pandas**, `pandas.DataFrame.from_dict(samples, orient='index')` converts each summary into a table.

#### Variants of the RAD loci

The `rad_loci.vcf.gz` file has the variants in the RAD loci of the simulated samples. The reference of this VCF is the `reference_rad_loci.fa.gz` file, not the genome: `CHROM` is the ID of the locus, `POS` is the position in its sequence (the first base is 1), and the alleles of the loci in the negative strand (`n`) are reverse complemented.

```sh
#CHROM  POS  ID  REF  ALT  QUAL  FILTER  INFO                                         FORMAT  ri_pop1_01  ri_pop1_02
t00p    4    .   A    G    .     PASS    ref_pos=chr1:11817;ref_alleles=A,G;cutsite  GT      0|0         .|0
t00p    25   .   A    C    .     PASS    ref_pos=chr1:11838;ref_alleles=A,C          GT      0|1         .|1
t01n    112  .   G    T,A  .     PASS    ref_pos=chr1:45025;ref_alleles=C,A,T        GT      1|2         0|0
```

Dropped alleles do not have any reads, so their genotypes are missing (`.`) in all the variants of the locus. In this example, the first allele of `ri_pop1_02` is dropped in `t00p`. The `INFO` column has:

* `ref_pos`: the position of the variant in the reference genome, as in `ri_master.vcf.gz`. That file has the genotypes of all the alleles, including those that are dropped. The characters `%`, `;`, `=`, `,`, and spaces in the chromosome ID are replaced by their [percent encoding](https://en.wikipedia.org/wiki/Percent-encoding), since they have another meaning in this column.
* `ref_alleles`: the reference and alternative alleles in the genome, as in `ri_master.vcf.gz`.
* `cutsite`: the variant alters the main cutsite. All the alleles with this variant are dropped, so the samples only have the reference allele or missing genotypes. To remove these variants, use `bcftools view -e 'cutsite=1' rad_loci.vcf.gz`.

The sequence of the loci does not always include the whole cutsite, only the part that remains after the digestion, e.g., `TGCAGG` in SbfI (`CCTGCA/GG`). Variants in the rest of the cutsite are not in this file, but the alleles that they drop are still missing in the other variants of the locus. Variants that none of the samples have are not included either.

### RAD reads

The `rad_reads/` directory contains per-individual gzipped paired-end fasta (or fastq) files containing the RAD reads for each simulated sample. For each individual read, the fasta headers contain the following information:

```sh
reference_locus_id:sample_id:allele_i:cigar:clone_id:duplicate_i/read_pair
```

The basename of the read, which contains `reference_locus_id:sample_id:allele_i`, comes from the source locus of the reads. `cigar` shows where the two reads of the pair are in the reference locus (see below). `clone_id` refers to the source template id, while `duplicate_i` is the duplicate number for each read in the clone. `read_pair` is the standard designation for paired-end reads, `/1` for forward read and `/2` for the corresponding paired read.

Notice in the fasta example below that for reads 3 and 4, they both have a `clone_id` of 3. Read 3 has a `duplicate_i` of 1, meaning it is the first read in the clone. Read 4 has a `duplicate_i` of 2, meaning it is the second read in the clone and thus a duplicate product of PCR.

```sh
>t5n:ri_pop1_01:a2:145M60N150M:1:1/1
TGCAGGCTTAGGCTACACCCAACGAGCCACTGGGTGCAGTTGGACCCGAGGGATCTGTAT...
>t4n:ri_pop1_01:a1:145M12N150M:2:1/1
TGCAGGTCTCCTGCTACCACCATTCCACCTGTGCAGCTCATCCAGAATGCAGCAGCTCCA...
>t2n:ri_pop1_01:a2:100M2D45M71N150M:3:1/1
TGCAGGAAGAGACGAACCCATCGCCAGTACCACCCCCTGTACATCTGACATCACTCTTAC...
>t2n:ri_pop1_01:a2:100M2D45M71N150M:3:2/1
TGCAGGAAGAGACGAACCCATCGCCAGTACCACCCCCTGTACATCTGACATCACTCTTAC...
>t5p:ri_pop1_01:a1:252M:4:1/1
TGCAGGGCTTCCACTCCATACTTGTAAAATTAGGGGAAAACACTTTTTTTAACCTCCCAG...
```

The `cigar` is shared by both reads, so they have the same name. It is the alignment of the template molecule to the reference locus, which always starts at the first base of the locus (i.e., the cutsite), and it is in the direction of the locus. In addition to the `M`, `D`, and `I` of the alleles (see above), it has an `N` for the bases of the locus between the two reads:

* `145M60N150M`: the forward read has the first 145 bases of the locus, and the paired read is 60 bases after it (bases 206 to 355). Here, the forward read is shorter because of its 5 bp barcode.
* `100M2D45M71N150M`: the forward read also has a deletion of two bases.
* `252M`: there is no `N`, so the reads overlap. The forward read has the first 145 bases, and the paired read has the last 150.

The forward read always has the first bases of the `M` and `I` operations, and the paired read has the last ones. The sequence of the paired read is the reverse complement of the locus. PCR and sequencing errors are substitutions, so they are not in the CIGAR.

The indels between the two reads cannot be seen in the CIGAR, since the `N` only counts bases of the reference locus. To find the exact insert size and gap, use `get_sample_templates()` in Python, which combines the reads and the alleles of a sample:

```python
import radinitio

for name, details in radinitio.get_sample_templates('ri_pop1_01', 'output_directory/rad_reads', 'output_directory/rad_alleles'):
    print(name, details['insert_len'], details['gap'], details['gap_cigar'], details['overlap'], details['read1'], details['read2'])
```

For each read pair, `details` has:

* `insert_len`: the insert size.
* `gap` and `gap_cigar`: the number of bases of the insert that are not in the reads, and their alignment.
* `overlap`: the number of bases of the insert that are in both reads.
* `read1` and `read2`: the first position of each read in the reference locus (starting from 1), and its CIGAR.

The exact alignment of each read can also be saved in SAM format, see [below](#read-alignments).

The contents of `rad_reads/` contain the main output of RADinitio. These reads behave as empirical paired-end reads and are fully compatible with the majority of bioinformatic software. Reads can be exported in both fasta (default) and fastq formats, as specified by the `--read-out-fmt` option in the `radinitio` wrapper. Both output formats report the sample allele information, as well as the identity of PCR clones.

### Read alignments

With the `--read-sam` option, RADinitio also saves the true alignments of the reads, in SAM format, to the `rad_alignments/` directory. These are the positions from which the reads were simulated, not the result of an aligner. The reads in `rad_reads/` are always saved, and are the same with and without this option.

```sh
radinitio --genome ./genome/reference.fa.gz --out-dir ./output/ --read-sam both
```

There is one file per sample in each directory:

* `rad_alignments/genome/<sample>.sam` (`--read-sam genome` or `both`): the reference is the genome. It can be compared with the same reads after aligning them to the genome, and has the same positions as `ri_master.vcf.gz`.
* `rad_alignments/locus/<sample>.sam` (`--read-sam locus` or `both`): the reference is the RAD loci in `reference_rad_loci.fa.gz`. All the loci start from the cutsite, including those in the negative strand, so the forward reads are always in the forward strand. It has the same positions as `rad_loci.vcf.gz`.

Each read has its own position and CIGAR, without the `N` of the read names. In addition to the standard columns, the alignments have these tags:

* `RG`: the sample.
* `MI`: the number of the clone. Reads of the same sample with the same number are PCR duplicates. They are not marked as duplicates in the SAM flag, since many programs ignore marked reads.
* `XI`: the exact insert size. The template length (`TLEN`) is in bases of the reference, so it is different if there are indels.

The name of each alignment is that of the read, without the `/1` or `/2`, as in the output of aligners. The two reads of a pair have the same name, and the SAM flag shows which one is the forward (`0x40`) and the paired read (`0x80`). The CIGAR in the name is the one shared by the pair, in the direction of the locus, while the sixth column has the CIGAR of each read, in the direction of the reference.

The mapping quality is 60 in all the reads. The alignments are in the same order as the reads.

**NOTE:** The SAM files are plain text, without compression, so they can be much larger than the reads. We recommend converting them to sorted BAM files with [samtools](https://www.htslib.org/), and then deleting the SAM files:

```sh
samtools sort -o ri_pop1_01.bam rad_alignments/genome/ri_pop1_01.sam
samtools index ri_pop1_01.bam
```

When comparing them with an aligner, note that the same indel can be placed in several positions of a repeat, and that aligners can clip or misplace the ends of reads with indels near them. In these cases the positions are different, even if the read is in the right place.

The files can also be made after a run, in Python. The lengths of the chromosomes are only needed for the coordinates of the genome:

```python
import radinitio

genome = radinitio.load_genome('genome/reference.fa.gz')
radinitio.write_sam_files(
    out_dir='output_directory/rad_alignments',
    sam_format='both',
    popmap_file='output_directory/popmap.tsv',
    reads_dir='output_directory/rad_reads',
    alleles_dir='output_directory/rad_alleles',
    loci_file='output_directory/ref_loci_vars/reference_rad_loci.fa.gz',
    chrom_lens={ chrom_id : chrom.len for chrom_id, chrom in genome.items() })
```

## Questions?

If you have any questions or are encountering any problems when running **RADinitio**, please drop your questions in the [Stacks-users mailing list](https://groups.google.com/g/stacks-users). Bugs can also be reported on the [GitHub issues page](https://github.com/arcolon14/radinitio/issues).

## Changelog

### RADinitio `1.3.0` - Unreleased

* Feature: Added the `--seed` option to generate reproducible simulations. The seed of each run is reported in the log.
* Feature: The `radinitio` command now always runs with the Python installation it was installed into, instead of the first `python3` in the `PATH`.
* Feature: Added custom demographic models with `--demography`, which uses files in the `demes` format or one of the five examples provided, and `--samples` to select the number of individuals per population. The diversity and Fst of the simulated populations are reported in the log, and the model is saved in `demography.yaml`.
* Feature: The alleles of the simulated variants now come from **msprime**, using the bases of the reference genome and the selected substitution model. The simulated variants of each chromosome now have these alleles, instead of `0` and `1`. Sites can now have three or more alleles, which are all included in `ri_master.vcf.gz`, the RAD alleles, and the reads. In Python, `RADVariant` and `variant_vcf_to_rad()` now use a list of alternative alleles.
* Feature: Indels are now simulated separately from substitutions, over the same genealogies. The simulated variants of each chromosome now include them. The log reports the number of indels, and of variants removed because they overlap with one.
* Feature: Added the `--mut-kappa` option to set the kappa (transition/transversion bias) of the substitution model. The `equal`, `ts`, and `tv` models are the same as a kappa of 1, 2, and 0.5.
* Feature: Updated the population simulations to the current **msprime** functions, which replace the deprecated `msprime.simulate()`. Version 1.3.4 or higher is now required. Scripts can define the population with the new `PopulationOptions()` and `island_model()`, and the previous arguments still work.
* Feature: The command used for each run is now reported in the log.
* Feature: The log now reports the number of variants in the retained loci and in their cutsites, and the number of reads, PCR duplicates, and reads with PCR errors. There is a warning if any of the samples do not have reads.
* Feature: The samples are now named after their population, e.g., `ri_pop1_01`, instead of `msp_00`. The default populations are now `pop1`, `pop2`, etc., so `pop1` is now the first population instead of the second. Names of sampled populations can only have letters and numbers, and up to 20 characters. Scripts that look for `msp_` need to be updated.
* Feature: The simulated variants of each chromosome are now saved as compressed tree sequences by default (e.g., `chr1.trees.tsz`). These also have the genealogies, and can be opened with `tszip.load()` and analyzed with `tskit`. This adds `tszip` to the dependencies. Use `--sim-out-fmt vcf` to save VCFs, as before. The directory is now `msprime_variants/`, instead of `msprime_vcfs/`, for both formats. The other results are the same.
* Feature: Added a VCF with the variants of the RAD loci (`rad_alleles/rad_loci.vcf.gz`), with their position in the locus and in the genome. Dropped alleles have missing genotypes, and the variants that alter the main cutsite are labelled.
* Feature: The `dropped_alleles.tsv.gz` file now has the reason why each allele was dropped: `1` if it lost the main cutsite, and `2` if it lost the second cutsite in ddRAD libraries. Previously, all the dropped alleles had a `1`.
* Feature: The log now has a summary of the dropped alleles. `summarize_dropped_alleles()` gives the numbers of each sample and each locus in Python, and `get_sample_dropped_alleles()` the dropped alleles of one sample.
* Feature: The headers of the alleles now have their real CIGAR, aligned to the reference locus (e.g., `cig=300M2D698M`). Previously, all the alleles had the same one, even with indels.
* Feature: The names of the reads now have the CIGAR of their template molecule, before the number of the clone (e.g., `t5n:ri_pop1_01:a2:145M60N150M:1:1/1`). It shows where the two reads are in the reference locus, with an `N` for the bases between them. `get_sample_templates()` gives the exact insert sizes in Python. Scripts that split the names of the reads need to be updated, as they now have one more field.
* Feature: Added the `--read-sam` option to save the true alignments of the reads in SAM format, with the coordinates of the genome, the RAD loci, or one file for each. `write_sam_files()` makes them from a finished run in Python. The reads are always saved.
* Feature: Added the `--cpus` option to simulate several chromosomes at the same time, and to make the alleles, the reads, and the SAM files of several samples. The results for a given seed are the same with any number of processes. Each process needs its own memory.
* Feature: `--pcr-cycles` now selects the `inheff` model if there is no `--pcr-model`. The default is 0 cycles, without PCR. In Python, the parameters of the PCR models now have the same default values as in the command line.
* Bug Fix: The `lognormal` and `logskewnormal` PCR models now finish in under a second with the default options. Previously, they were too slow to be used. The `inheff` and `inheffbeta` models are also faster with many PCR cycles.
* Bug Fix: PCR duplicate rates are now correct with a high depth/complexity ratio. Previously, they could be reported as 0%. RADinitio now stops if the ratio is too high for the PCR model.
* Bug Fix: New model for PCR errors, in which each copy of a molecule can have a new error. Previously, each clone could only have one, so PCR errors were too rare in libraries with many PCR cycles, or with the log-normal models. The `max_iter` option of `PCRDups()` was removed, along with four functions of the previous model: `mutated_node_freq()`, `prob_pcr_no_error()`, `per_clone_no_error_prob_log_dist()`, and `generate_mut_node_log_distrib()`. `adjust_dist_of_ampl_errors()` was replaced by `get_ampl_error_distrib()`.
* Bug Fix: Demographic parameters are now checked. Previously, runs without migration between populations, or with a negative growth rate, could continue forever without any message.
* Bug Fix: Simulations no longer have several variants at the same position.
* Bug Fix: Variants are no longer simulated in regions with Ns, and the reported diversity does not include these regions.
* Bug Fix: Sequencing errors in the reverse reads now increase towards the 3' end, as in the forward reads. Previously, they were more frequent at the start of the reverse reads. This affected previous releases, but not the total number of errors.
* Bug Fix: The bases after a barcode now have the sequencing error rate of their position in the whole read, and PCR errors are only added to the bases that are sequenced.
* Bug Fix: Each allele now has half of the coverage of a locus. Previously, one allele was not counted in samples with an odd number of them, so samples with a single allele had no reads. In FASTQ format, samples without alleles no longer stop the run.
* Bug Fix: RAD loci with some Ns are now simulated, up to the proportion set with `--lib-max-prop-n`. Previously, all loci with Ns were removed, although the log reported them as retained. Their Ns are also in the alleles and reads.
* Bug Fix: ddRAD loci near the start of a sequence are no longer removed if they fit in it.
* Bug Fix: The insert size range of ddRAD libraries now includes the remainder of the second cutsite. Previously, inserts could be longer than the maximum by a few bp, e.g., 3 bp with MspI.
* Bug Fix: Runs without any retained RAD loci now report it in the log, and stop with a clear error if there is a library to simulate. Previously, they failed with a `KeyError`.
* Bug Fix: RADinitio now stops with a clear error if there are problems in the input files: chromosomes in the list (`--chromosomes`) that are not in the genome, IDs that start with `>` or have a `/`, and repeated, empty, or missing sequences in the FASTA. Previously, some of these were ignored. Errors are now also written to the log.
* Bug Fix: RADinitio now stops if the output directory has the results of a previous run. Previously, it erased the log of that run, including its random seed, before failing.
* Bug Fix: PCR options without PCR cycles or a PCR model, or that do not apply to the selected model, now stop with an error. Previously, they were ignored, although the log reported them.
* Bug Fix: `--make-library-seq` now stops if the variants were simulated with a different genome, or if any of the selected sequences were not simulated. Previously, the alleles were wrong, or did not have any variants, without an error.
* Bug Fix: Gzipped genomes are now found from their contents, so they can have any extension.
* Bug Fix: `fix_genome_bases()` only removes the `.gz` extension from the path, and does not replace an existing file. Previously, `zebra.fa.gz` was written to `ebra.fa.gz`.
* Bug Fix: Options that are not valid now stop with a clear error, including a coverage of 0 or less, and a wrong `--make-pop-sim-dir`. Options that a pipeline stage does not use have a warning.
* Bug Fix: sdRAD libraries with a mean insert size close to the read length are no longer rejected, e.g., 200 bp with reads of 150 bp.
* Bug Fix: The genotypes of each sample are now found by its name. Previously, they were found by the order of the samples in `popmap.tsv`, so removing or reordering samples before `--make-library-seq` gave them the genotypes of other samples. Samples that are repeated, or that are not in the simulated variants, now stop with an error. In scripts, `extract_rad_alleles()` now also needs the path to the merged VCF.
* Bug Fix: Indels that leave the sequence of the cutsite intact, e.g., deleting one of the two `C` in `GAATTCC`, no longer drop the allele. These were about 9% of the indels in a cutsite. In scripts, `filter_rad_variants()` now also needs the genome.
* Other: Python 3.11 or higher is now required, since older versions have reached their end of life.
* Other: Moved the package configuration from `setup.py` to `pyproject.toml`.
* Other: Split the code into modules, and removed five unused functions: `simulate_pcr_inherited_efficiency()`, `get_library_clone_size_distribution()`, `log_convert_ampl_clone_dist()`, `determine_seq_clone_size_error()`, and `chrom_set()`.
* Other: Added warnings when the number of sampled individuals is larger than the population size, and for very high mutation rates.
* Other: The reads, alleles, and all other compressed files are now written several times faster, with a lower compression level. The files are slightly larger.
* Other: The log now includes the versions of Python, `tskit`, `tszip`, and `demes`.
* Other: The log now shows the position of the cut of enzymes with a 3' overhang, e.g., `CCTGCA/GG` for SbfI instead of `CC/TGCAGG`. The loci and reads were already correct. Also fixed the name of HindIII.

### RADinitio `1.2.5` - 2026 Dec 27

* Bug Fix: Variants inside negative-strand RAD loci were ignored, so about half of the loci had no variation. This affected all previous releases since `1.0.0`.
* Bug Fix: Variants at a cutsite now drop the allele in both of the loci that share it. This includes deletions that only remove part of the cutsite.
* Bug Fix: Variants at the cutsite are now identified using the selected enzyme. Previously, SbfI was always used.
* Bug Fix: ddRAD alleles that lose their second cutsite are now dropped, and reported in the log of dropped alleles.
* Bug Fix: Fixed a `ValueError` when a variant is simulated at the first position of a sequence.
* Bug Fix: The `ts` substitution model now favors C>T over C>G.

### RADinitio `1.2.4` - 2026 Dec 27

* Bug Fix: Replaced `pkg_resources`, which has been removed from recent versions of `setuptools`, with `importlib.metadata`. This fixes a `ModuleNotFoundError` when starting **RADinitio** in new installations.
* Other: Reworked the parsing and check of input chromosome IDs. The chromosome list must contain a single ID per line; empty lines and comments (`#`) are skipped.
* Other: Moved the source code repository to GitHub (<https://github.com/arcolon14/radinitio>).
* Other: Fixed citations and broken links in the docs.

### RADinitio `1.2.3` - 2024 Jul 17
* Bug Fix: Fixed `TypeError` when missing dd cutsutes are missing in template sequences.
* Feature: Updated report when merging simulated VCFs.

### RADinitio `1.2.2` - 2024 Feb 20

* Others: Changed Python requirements to `>=3.9.0`, since support for older versions has been dropped from `numpy` and other dependencies.

### RADinitio `1.2.1` - 2023 Jun 26

* Bug Fix: Updated error in `setup.py` python version requirements.
* Others: Fixed typos and other small errors in the docs.

### RADinitio `1.2.0` - 2023 Jun 23

* Feature: Updated to `decoratio` PCR amplification models
* Feature: Updated reporting of RAD loci tally
* Feature: Several advanced options available in `radinitio` wrapper
* Bug Fix: Program now prints warning and stops when no sequences are loaded from genome.
* Other: General re-working and refactoring of main functions.
* Notes: Long overdue update! Finally had time to work on some very needed changes.

### RADinitio `1.1.1` - 2019 Sep 12

* Bug Fix: Fixed compatibility with updated version of `msprime` and `tskit`

### RADinitio `1.1.0` - 2019 Aug 06

* Feature: Added pipeline substage functions (`make-population`, `make-library-seq`, `tally-rad-loci`)
* Feature: Added log of dropped alleles when inserting variants.
* Bug Fix: Fixed report of insert sizes in various logs
* Bug Fix: Fixed error in `NlaIII` enzyme
* Other: **msprime** model generation now added as a function in `__init__`
* Other: Changed default value for template/read ratio in PCR model
* Other: Added `--version` flag in main wrapper. Also reported in other intermediary files.
* Other: General formatting updates to logs.

### RADinitio `1.0.3` - 2019 May 16

* Fixed bug when reporting number of loci in log
* Changed the requirements of the output directory - it now MUST exist

### RADinitio `1.0.2` - 2019 May 13

* Updated contents of package distribution build.

### RADinitio `1.0.1` - 2019 May 13

* FASTA parser now handles empty lines and comments.
* Program reports when non-canonical characters are present in the genome.

### RADinitio `1.0.0` - 2019 May 08

* First public release of RADinitio.

## Authors

**Angel G. Rivera-Colon**  
Institute of Ecology and Evolution, University of Oregon  
Department of Evolution, Ecology, and Behavior, University of Illinois at Urbana-Champaign  
<arcolon14@gmail.com>

**Nicolas Rochette**  
Department of Evolution, Ecology, and Behavior, University of Illinois at Urbana-Champaign  
<nic.rochette@gmail.com>

**Julian Catchen**  
Department of Evolution, Ecology, and Behavior, University of Illinois at Urbana-Champaign  
<jcatchen@illinois.edu>
