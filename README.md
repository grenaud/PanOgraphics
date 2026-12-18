# PanOgraphics

[![GitHub release](https://img.shields.io/github/v/release/grenaud/PanOgraphics)](https://github.com/grenaud/PanOgraphics/releases/latest)
[![install with bioconda](https://img.shields.io/conda/vn/bioconda/panographics.svg?label=bioconda&color=brightgreen)](https://bioconda.github.io/recipes/panographics/README.html)
[![Ubuntu PPA](https://img.shields.io/badge/Ubuntu%20PPA-grenaud%2Fpanographics-E95420.svg?logo=ubuntu&logoColor=white)](https://launchpad.net/~grenaud/+archive/ubuntu/panographics)
[![License](https://img.shields.io/github/license/grenaud/PanOgraphics)](LICENSE)

**A gooey viewer for pangenome graphs** — the sister of
[DemeOgraphics](https://github.com/grenaud/DemeOgraphics).

A pangenome graph holds many genomes of one species or group in one variation graph: thousands of human
mitogenomes, the mitogenomes of hundreds of taxa, or any other set of mostly collinear genomes. PanOgraphics lays it
out along one **backbone** genome. The backbone is a tube of goo; wherever some genomes differ, the tube splits
into **strands**, one per allele, as thick as the number of genomes carrying it. Select a haplotype and it runs through the goo as a
gold thread; select a clade and its alleles light up in cyan. A circular graph is shown as a turning wheel, a linear
one as a strip. Aligned reads (GAM, GAF, BAM, SAM) can be shown underneath, IGV-style, with a ranking of the genomes
that fit them best. PanOgraphics only reads graphs; what it shows can be exported as PNG (at any DPI) or vector PDF.

![The strand view: one clade of 78 human mitogenomes selected (cyan), one genome followed as a gold thread](docs/screenshots/strip_clade.png)
*The strand view of the 78-genome sample graph. The J2a1a1 clade is selected (cyan) and J2a1a1a1 is followed as a
gold thread; the rows at the bottom mark where each selected genome leaves the backbone.*

## Installation

### Bioconda

With [Bioconda](https://bioconda.github.io/) set up (the package runs wherever Java 17 or newer does):

    conda install -c bioconda panographics

### Ubuntu PPA

On Ubuntu 24.04 LTS (noble) and 26.04 (resolute), install panographics from the author's
[Launchpad PPA](https://launchpad.net/~grenaud/+archive/ubuntu/panographics):

    sudo add-apt-repository ppa:grenaud/panographics
    sudo apt update
    sudo apt install panographics

Both packages install the `panographics` command, which runs `java -jar` on the packaged jar and takes the same
arguments as `java -jar PanOgraphics.jar` below. Extra Java options, e.g. more memory for euka's database, go in
`PANOGRAPHICS_JAVA_OPTS` (`PANOGRAPHICS_JAVA_OPTS=-Xmx6g panographics euka_dir/euka_db.giraffe.gbz`).

### Jar from the Releases page

With Java 17 or newer installed, download `PanOgraphics.jar` from the
[latest release](https://github.com/grenaud/PanOgraphics/releases/latest) and run it with `java -jar PanOgraphics.jar`.

### From source

See below: `./build.sh` needs only a JDK.

## Getting started

You need Java 17 or newer. Build the jar with `./build.sh` (only a JDK, no Maven or Gradle), then:

```
java -jar PanOgraphics.jar                                   # start, then File → Open
java -jar PanOgraphics.jar examples/toy.gfa                    # a made-up graph: 8 haplotypes, 5 variable sites and a deletion
java -jar PanOgraphics.jar tmfiles/graph.giraffe.gbz         # vgan's 12,852-haplotype graph (≈8 s to open)
java -jar PanOgraphics.jar circular_tmfiles/graph.giraffe.gbz  # TrailMix's circular database: opens as a wheel
java -Xmx6g -jar PanOgraphics.jar euka_dir/euka_db.giraffe.gbz  # euka: 335 taxa as separate pieces (≈15 s)
```

Only a tiny made-up graph (`examples/toy.gfa`) is in this repository. The `tmfiles/` (HaploCart), `circular_tmfiles/` (TrailMix) and
`euka_dir/` (euka) databases come with [vgan](https://github.com/grenaud/vgan); see the "Database files" section
of its README. Unpack them next to the jar to run the commands above and the full tests.

You can also drop a `.gbz` or `.gfa` file onto the window. A Newick tree and bedGraph tracks (for example vgan's
`mappability.tsv`) in the same folder are picked up automatically.

## What you see

| Part | Shows |
|---|---|
| **Ring** (top left) | The whole circular genome: genes outside, variable spots as bumps, the selection's differences inside, and a lens on the part open in the strand view. Click or drag on it to move; scroll to zoom. |
| **Haplotypes** (bottom left) | The phylogeny, folded by haplogroup (`J2 › J2a › J2a1 …`), plus haplotypes that are not in the tree. Click a haplotype to follow it, a clade to select it all; Ctrl-click to add. Type to search. |
| **Strand view** (middle) | Far out: one drip per variable site (longer = more genomes differ). Closer: bubbles with one strand per allele. Closest: bases. The gene band and ruler use rCRS numbering. |
| **Wheel** (circular graphs; ◎ Wheel / Ctrl+W unrolls it into the strip and back) | The genome as a turning wheel of goo in the middle of the window. Drag to spin it (it coasts a little after you let go); the spot under the needle at the top is magnified by as much as you zoom (scroll), so its sites open into bubbles and then bases. Double-click a spot to turn it to the top. The wheel, the strand view and the ring always look at the same position, and the middle of the wheel lists the alleles under the needle. |
| **Rows** (bottom of the strand view) | One row per selected genome, marked wherever it leaves the backbone. |
| **Inspect** tab | Exact values for the selected site (its alleles, carriers, sequences), haplotype (its differences) or clade (mutations shared by all members, and those in most). |
| **Mutations** tab | The followed haplotype as a HaploGrep-style list, e.g. `73G 263G 315.1C 523d 16519C`. |
| **Problems** | Incomplete haplotypes, duplicate names, tree mismatches and private ends, in plain words. Click to jump. |
| **Piece** (toolbar, only for graphs of separate pieces) | Which piece is shown, e.g. which taxon of euka's database. |

**The main view follows the graph.** A graph is circular when it closes the genome itself: a GFA link or a path step
from a path's end back to its start, or paths that run on past the origin (TrailMix's and HaploCart's graphs do this
so that reads can map across it). A circular graph opens as the wheel; a linear one, such as vgan's 12,852-haplotype
graph (cut at rCRS position 1), opens as the strip, and the Wheel button is off. The ring at the top left is always
round.

![A circular graph shown as a wheel](docs/screenshots/wheel.png)
*TrailMix's circular graph as a wheel, with HV4b followed: its differences from the backbone are labeled around the
rim, and the spot under the needle is listed in the middle.*

**Separate pieces.** Some graphs hold unrelated pangenomes side by side; euka's database has one connected piece per
taxon (335 of them, 5,846 genomes). PanOgraphics finds the pieces (genomes that share no node, directly or through
other genomes), names them from a euka-style `.clade` file next to the graph when there is one (otherwise after their
first genome), and shows one at a time, each along its own backbone. Pick the piece in the toolbar, or with
`--piece NAME` on the command line.

![euka's ant piece with ant reads](docs/screenshots/euka_pieces.png)
*euka's database: the Formicidae piece (28 ant mitogenomes), opened on its own because the loaded ant reads lie on
it. The Reads tab ranks* Formica selysi *first.*

**Go to** accepts a position (`16519`, `315.1`), a range (`16024-16383`), a gene (`ND5`, `12S`, `D-loop`), a
haplotype or a clade name. **N** / **P** jump to the next / previous difference of the followed haplotype; **F**
shows the whole genome. Right-click a strand or a base to select the genomes that carry it or differ there;
**Use as backbone** lays everything out along another genome (e.g. `mt-MRCA` for RSRS-like notation).

## Reads

**Reads…** (toolbar, File → Load reads, Ctrl+R, or drop the file on the window) shows aligned reads under the goo,
the way a genome browser such as IGV does, and says which genomes fit them:

- **Formats**: GAM and GAF (from `vg giraffe` or any aligner to the graph; gzip/BGZF is fine), and BAM or SAM
  aligned to one genome of the graph (named as in the graph; `chrM`, `MT` and `NC_012920` count as `rCRS` or
  `H2a2a1` when the graph has them). Linear alignments are turned into walks through the graph along that genome.
- **Coverage hill**: reads per base, striped in base colors where at least a fifth of the reads show another base
  than the backbone (indels in violet).
- **Pileup**: one capsule per read, pointed at the end it was read towards (pale: mapping quality 0). A block in a
  strand's color means the read takes that strand (that allele) of the goo; a letter (A C G T) is a base that no
  genome of the graph has (an error, damage or a new mutation); a gap is a deletion, a violet tick an insertion and a
  faint tail an unaligned (clipped) end. Scroll over the pileup for more rows.
- **Counters on the strands**: how many reads take each allele (pink: a way through the site that no genome takes).
- **Click a read** to select the genomes it fits (the best fit overall becomes the gold thread); double-click to zoom
  to it; right-click to copy its name.
- **Reads tab**: a leaderboard of the genomes that explain the reads best (fewest read-sites that disagree), with
  *Use the best fit as backbone*; the sites where the reads disagree among themselves (at least 15% of 5 or more
  reads take another way: a mixture, heteroplasmy, contamination or damage; a read at a site where a genome's allele
  is unknown counts as half a disagreement for it); and, for a graph of pieces such as
  euka's, how many reads lie on each other piece. If none lie on the piece shown, the piece with the most opens.
- **Wheel**: a coverage ring around the outside.
- Reads are placed again when another piece or backbone is shown. A read crossing the origin of a circular genome
  is drawn at both ends of the strip.

![Clicking a read](docs/screenshots/reads_click_a_read.png)
*Reads simulated from HV4b on TrailMix's circular graph. The clicked read (gold outline) fits 108 of the 126 genomes,
which are now selected; HV4b, the best fit overall, is the gold thread. Strand counters show how many reads take
each allele.*

![All reads and the leaderboard](docs/screenshots/reads_whole_genome.png)
*The whole genome with its coverage hill and pileup. The Reads tab puts HV4b first, with 6 disagreeing read-sites
against 45 for the runner-up.*

![Reads on the wheel](docs/screenshots/reads_wheel.png)
*On the wheel, coverage is drawn as a ring around the outside.*

`examples/reads/` holds vgan's HV4b test reads (2,326 reads, simulated from HV4b) aligned with `vg giraffe` to the
circular TrailMix graph (`HV4b.gam`, `HV4b.gaf.gz`) and surjected onto HV4b (`HV4b.bam`), and vgan's ant reads
aligned to euka's database (`formicidae.gam`):

```
java -jar PanOgraphics.jar --check circular_tmfiles/graph.giraffe.gbz --reads examples/reads/HV4b.gam
java -Xmx6g -jar PanOgraphics.jar --check euka_dir/euka_db.giraffe.gbz --piece Formicidae --reads examples/reads/formicidae.gam
```

## Exporting the view

**Export view…** (toolbar, or File → Export, Ctrl+E for PNG and Ctrl+Shift+E for PDF) saves the main view, strip or
wheel, as it is on screen (without the hover label):

- **PNG** at the resolution you choose (default 300 DPI). The picture keeps the view's size on screen (96 pixels per
  inch) and gets DPI / 96 times as many pixels; the DPI is recorded in the file, so a 1,400-pixel-wide view at 300 DPI
  is a 4,375-pixel picture that prints 14.6 inches wide.
- **PDF**, one vector page of the same size (0.75 pt per screen pixel). Lines, gradients and text stay sharp at any
  zoom; text is stored as outlines, so no fonts are needed to open it.

## Speed

Drawing borrows the tricks of map viewers. The strip is drawn once into an image three screens wide (at the
screen's pixel density); panning slides that image and hovering only draws a small label over it, so neither redraws
the goo (about 1 ms per frame instead of 25 ms on the 12,852-genome graph). While you zoom or a jump glides, the old
image is stretched, and it is drawn again sharp when the motion stops. The wheel is cached the same way and simply
rotated while it spins (when its top is not magnified). The ring keeps its costly part as an image and only redraws
the lens. Nothing is drawn while nothing changes.

## Files

- **Reads** GBZ (vg / giraffe, GBZ v1 with a GBWT v5, as written by current vg) and GFA 1.0/1.1 with `P` or `W`
  lines, plain or gzipped. Newick trees; names rewritten by IQ-TREE (`+ * '` → `_`) are matched back to haplotypes.
- **Never changes the graph.** `--export-gfa` converts a graph (e.g. GBZ → GFA, keeping a circular graph's closing
  link, with paths one turn long). To get a GBZ back:
  `vg gbwt -G out.gfa --gbz-format -g out.gbz`.
- **Exports** the view as PNG or PDF; genomes as FASTA and HaploGrep HSD; the tree as Newick.

## Command line

```
java -jar PanOgraphics.jar --check GRAPH                       # summary and problems
java -jar PanOgraphics.jar --mutations GRAPH NAME...           # HaploGrep-style mutation lists
java -jar PanOgraphics.jar --export-gfa GRAPH OUT.gfa[.gz]     # e.g. GBZ → GFA
java -jar PanOgraphics.jar --export-fasta GRAPH OUT.fa [NAME...]
java -jar PanOgraphics.jar --render GRAPH OUT.png|OUT.pdf [W H] [--dpi 300] [--region 16000-16569] [--hap NAME] [--wheel|--strip]
```

`--reads FILE` (GAM, GAF, BAM or SAM) adds reads: `--check` then prints where they lie and the genomes that fit them
best, and `--render` draws them.

Every command takes `--backbone NAME` (default: a path named `rCRS`, or `H2a2a1`, which is the rCRS in PhyloTree,
otherwise the first path) and, for a graph of separate pieces, `--piece NAME` (a piece's name or the name of one of
its genomes; `--check` lists the pieces). `--render` draws a circular graph as the wheel and a linear one as the
strip unless told otherwise; `W` and `H` are screen pixels (default 1400 × 700).

## How the pangenome is modeled

- **Sites.** Each path is cut at its visits to backbone nodes. Stretches that leave the backbone are detours, and
  overlapping detours merge into sites. Every haplotype carries one allele (a node walk) per site. 12,852 human
  mitogenomes become 3,234 sites and 9,268 alleles. The model holds them in about 55 MB, and every path is rebuilt
  exactly.
- **Circular graphs.** To let reads map across the origin, TrailMix's and HaploCart's graphs store every path as one
  full turn plus its first ~150 bp again. A path whose end repeats its own start is read as one turn, and the genome
  is marked circular.
- **Private ends.** Some genomes leave the backbone and never return (52 in vgan's graph, with private 3′ ends).
  They are kept as *tail sites*, so that one odd genome does not merge all downstream variation into one giant site.
- **Numbering.** Positions are counted along the backbone. When the backbone is a human mitogenome, it is aligned
  to the bundled rCRS (NC_012920.1) instead, and positions and mutations use rCRS
  numbering, and bases the rCRS lacks get labels like `315.1`. Indels are placed at the 3′-most position, as in
  PhyloTree. Some graphs carry `N` placeholder bases where other lineages have insertions; they appear in mutation
  lists (so that lists rebuild genomes exactly) but are left out of HSD exports.
- **Pieces.** If some genomes never touch the backbone, the graph is split into its connected pieces (one pass over
  all paths; 13 s for euka's 5,846 genomes and 6.9 million nodes) and each piece is built on its own when shown.

## Limits

- GBZ files are read, not written; convert with `--export-gfa` and vg.
- So far it has been tried only on mitochondrial pangenomes (16-20 kb genomes). Larger, less collinear pangenomes
  such as bacterial ones should load, but speed and memory on them are untested, and rearrangements show up as
  complex sites rather than as moved blocks.
- Built-in genes and rCRS numbering exist only for human mtDNA. Other genomes are numbered along their backbone, and
  **Numbering…** accepts any reference FASTA.
- Paths that start off the backbone are treated as ordinary sites (only private *ends* are special-cased). Inversions
  and repeats are shown as ordinary alleles and flagged as complex.
- GFA overlaps other than `0M` / `*` are ignored, with a note.
- Opening one piece of a gzipped GFA rereads the file once per genome of the piece; use plain GFA or GBZ for graphs
  of many pieces.
- Genes are drawn for human mitogenomes only (euka's taxa get a ruler along their backbone).
- Reads are held in memory (about 100 bytes each plus the name), fine for data sets of a few million
  reads; BAM/SAM are read whole, without an index. Secondary and supplementary alignments are skipped. Sites a read
  only partly covers are not called; a read's place inside a long alternative allele is approximate. A BAM/SAM
  aligned to a genome with unknown (missing) alleles is placed slightly off after each of them.

## Tests

The tests are self-contained programs (no JUnit). Each prints PASS/FAIL lines and exits non-zero on failure:

```
export PATH=$HOME/.local/jdk21/bin:$PATH   # or any JDK 17+
./build.sh
mkdir -p /tmp/pano-tests
javac --release 17 -cp build/classes -d /tmp/pano-tests/cls $(find test -name '*.java')
java -Xmx4g -cp build/classes:/tmp/pano-tests/cls panographics.model.NotationSelfTest
java -Xmx6g -cp build/classes:/tmp/pano-tests/cls panographics.io.IoSelfTest . /tmp/pano-tests
java -Djava.awt.headless=true -cp build/classes:/tmp/pano-tests/cls panographics.ui.ViewSelfTest . /tmp/pano-tests
java -Djava.awt.headless=true -cp build/classes:/tmp/pano-tests/cls panographics.export.ExportSelfTest /tmp/pano-tests
java -Djava.awt.headless=true -cp build/classes:/tmp/pano-tests/cls panographics.ui.ReadsSelfTest . /tmp/pano-tests
```

- `IoSelfTest`: GBZ and GFA reading, circular graphs, and that every genome survives a GFA round trip exactly
  (including the 12,852-genome graph).
- `ViewSelfTest`: graphs of separate pieces (finding, naming, opening each), the selection, and that the cached
  strand view still hits the right strand after it is slid along.
- `ExportSelfTest`: the PDF's structure, its pixels against Java2D's own drawing (rasterized with poppler's
  `pdftoppm` when installed), and the DPI recorded in a PNG.

## How to cite

PanOgraphics has no publication yet. <!-- TODO: add the PanOgraphics paper or preprint (and a DOI badge) once there is one. -->
Until then, please cite this repository (https://github.com/grenaud/PanOgraphics).

If you view vgan's databases with it, please also cite the tool whose database you use:

| Database | Please cite |
|---|---|
| HaploCart (`tmfiles/`) | Rubin JD, Vogel NA, Gopalakrishnan S, Sackett PW, Renaud G. *PLOS Computational Biology* 2023;19(6):e1011148. [doi:10.1371/journal.pcbi.1011148](https://doi.org/10.1371/journal.pcbi.1011148) |
| euka (`euka_dir/`) | Vogel NA, Rubin JD, Swartz M, Vlieghe J, Sackett PW, Pedersen AG, Pedersen MW, Renaud G. *Methods in Ecology and Evolution* 2023;14(11):2717–2727. [doi:10.1111/2041-210X.14214](https://doi.org/10.1111/2041-210X.14214) |
| TrailMix (`circular_tmfiles/`) | Boucher J, Vogel NA, Slon V, Sackett PW, Zavala EI, Renaud G. *bioRxiv* 2026 (preprint). [doi:10.64898/2026.11.21.768339](https://doi.org/10.64898/2026.11.21.768339) |

BibTeX:

```bibtex
@article{Rubin2023HaploCart,
  author    = {Rubin, Joshua Daniel and Vogel, Nicola Alexandra and Gopalakrishnan, Shyam and Sackett, Peter Wad and Renaud, Gabriel},
  title     = {{{HaploCart}: Human {mtDNA} haplogroup classification using a pangenomic reference graph}},
  journal   = {PLOS Computational Biology},
  year      = {2023},
  volume    = {19},
  number    = {6},
  pages     = {e1011148},
  publisher = {{Public Library of Science}},
  doi       = {10.1371/journal.pcbi.1011148},
  url       = {https://doi.org/10.1371/journal.pcbi.1011148}
}

@article{Vogel2023euka,
  author    = {Vogel, Nicola Alexandra and Rubin, Joshua Daniel and Swartz, Mikkel and Vlieghe, Juliette and Sackett, Peter Wad and Pedersen, Anders Gorm and Pedersen, Mikkel Winther and Renaud, Gabriel},
  title     = {{{euka}: Robust tetrapodic and arthropodic taxa detection from modern and ancient environmental {DNA} using pangenomic reference graphs}},
  journal   = {Methods in Ecology and Evolution},
  year      = {2023},
  volume    = {14},
  number    = {11},
  pages     = {2717--2727},
  publisher = {{Wiley}},
  doi       = {10.1111/2041-210X.14214},
  url       = {https://doi.org/10.1111/2041-210X.14214}
}

@article{Boucher2026TrailMix,
  author    = {Boucher, Jolan and Vogel, Nicola Alexandra and Slon, Viviane and Sackett, Peter Wad and Zavala, Elena Irene and Renaud, Gabriel},
  title     = {{{TrailMix}: Mixture Proportion and Placement Estimation of Ancient Hominin {mtDNA} Samples using a Pangenomic Reference}},
  journal   = {bioRxiv},
  year      = {2026},
  doi       = {10.64898/2026.11.21.768339},
  url       = {https://doi.org/10.64898/2026.11.21.768339}
}
```

## License

MIT. See [LICENSE](LICENSE).
