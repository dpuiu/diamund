# Diamund<br>DIrect Alignment for MUtatioN Discovery  
  
## Description

Diamund is a new, efficient algorithm for variant detection that compares DNA sequences directly to
one another, without aligning them to the reference genome. When used to analyze exome sequences
produces a dramatically smaller list of candidate mutations than previous methods, without losing
sensitivity to detect the true cause of a genetic disease.

## A guide to using diamund

### USAGE

```
perl diamund.pl {<patient>.fa|<patient>.fq[.gz|.gz2][,<patient_mates>.fq[.gz|.gz2]]} \
  {<parent1>.fa|<parent1>.fq[.gz|.gz2][,<parent1_mates>.fq[.gz|.gz2]]} \
  [{<parent2>.fa|<parent2>.fq[.gz|.gz2][,<parent2_mates>.fq[.gz|.gz2]]}] \
  {-e <exon_file>.fa|-x <exon_kmer_file>} \
  [options]
```
  
### Usage examples

`diamund.pl patient.fa father.fa mother.fa -e hg19_exome.fa -g 1,0,1 `  
or  
`diamund.pl patient.1.fq.gz,patient.2.fq.gz normal.1.fg.gz,normal.2.fg.gz -x 27mers-from-exome-sort`

### OPTIONS

|        |          |             |
|--------|----------|-------------|
| `-e` | `<exon_file>` | FASTA file with the sequence of all exons |
| `-x` | `<exon_kmer_file>` | Sorted exome kmer file (either the `-e` or `-x` option should be present in the input) |
| `-k\|kmer` | `<kmer_size>` | Kmer size for Jellyfish program |
| `-r\|recessive` |  | Run program in recessive mode (default: dominant) |
| `-t` | `<no_of_threads>` | Number of threads for the Jellyfish program |
| `-v` | `<kmer_vector_file>` | File with vector kmers (if available) |
| `-z` | `<vector_file>` | FASTA file with vectors |
| `-f` | `<filter_threshold>` | Only keep kmers in patient that appear more than the `<filter_threshold>` times |
| `-n` | `<read_no>` | Only keep assemblies that have at least `<read_no>` assembled reads |
| `-d` | `<vecscreen_data>` | Screen for vector contamination with VecScreen using the data from this directory |
| `-g` | `<[0\|1](,[0\|1])*` | A string of 0 and 1 separated by commas, signifying the sex associated with each data sample; `1` is male and `0` is female |
| `-l` | `<read_len>` | Read length (default: 100) |
| `-o` | `<output_file>` | Output file with variants called (default is STDOUT) |
| `-s` | `<sequence_depth>` | Sequence depth |
| `-y` | `<kmer_no>` | Assume kmers occurring this many times in normals are errors (default: 0) |
| `-c` | | Do not clean up the files |
| `-m` | | Use MUMmer instead of Kraken to align kmers to reads (default: no) |

## Download and installation

1.  Download and install the following local copies of each auxiliary packages and data files:  
    [For the official/latest version of these packages please see the [Other Links](#olinks) section.]  
          
### Auxiliary packages:

- [*Kraken*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/packages/kraken-0.9.1b.tgz) A system for assigning taxonomic labels to short DNA sequences.
- [*Samtools*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/packages/samtools-0.1.18.tar.bz2) A package for manipulating and analyzing large short-read alignment files.
- [*Jellyfish*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/packages/jellyfish-1.1.11.tar.gz) A fast, memory-efficient tool for counting k-mers in DNA sequences.
- [*Bowtie2*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/packages/bowtie2-2.1.0-linux-x86_64.zip) An ultrafast, memory-efficient aligner for sequencing reads.
- [*Minimo*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/packages/amos-3.1.0.tar.gz) A de novo sequence assembler based on the AMOS infrastructure.
- [*MUMmer*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/packages/MUMmer3.23-ald.tar.gz) A system for rapidly aligning whole genomes and large DNA sequences.

### Auxiliary data files:

- [*Precomputed k-mer files*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/data/27mers_exome_vect.tar.gz)  Contains 27-mers derived from vector sequences and exome sequences ; You may also generate your own k-mer files for use with the `-x` and `-v` options.
- Human reference genome and alignment index:  A FASTA file of the human `hg19` genome and the corresponding [*Bowtie2 index*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/data/hg19.tar.gz).
- [*UniVec data*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/data/UniVec.tar.gz) Vector sequence database used for contamination screening.

2.  Download and unpack the gzipped tar file [*diamund.tar.gz*](ftp://ftp.ccb.jhu.edu/pub/software/diamund/diamund.tar.gz).

```
tar -xzf diamund.tar.gz
```

3.  The tar will unpack into a directory named Diamund containing 2 files :

`diamund.pl`

`diamund.cfg` - a tab delimited file with 2 columns:

- 1st col - has the name of the auxiliary software and data files needed by diamund.pl (do not change that).
- 2nd col - you need to update this with the path for the corresponding software/data file found in the first column.

An email for feedback and bug report soon will be available soon.  
  
## Other links
  
Bellow are links to the latest verions of the software listed above (just be aware they may not be compatible with `diamund.pl`):
- [*Samtools*](https://samtools.sourceforge.net/)
- [*Bowtie2*](https://bowtie-bio.sourceforge.net/bowtie2/index.shtml)
- [*Kraken*](https://github.com/DerrickWood/kraken/wiki)
- [*Jellyfish*](https://www.cbcb.umd.edu/software/jellyfish/)
- [*Amos(Minimo)*](https://sourceforge.net/apps/mediawiki/amos/index.php?title=AMOS)
- [*Mummer*](https://mummer.sourceforge.net/)
- [*UniVec*](ftp://ftp.ncbi.nih.gov/pub/UniVec/)

# Additional Documentation

See the repository's [Wiki](https://github.com/salzberg-lab/diamund/wiki) for additional documentation.

## Publication

PMC: [https://pmc.ncbi.nlm.nih.gov/articles/PMC3143108/](DIAMUND: direct comparison of genomes to detect mutations)
