/*

Copyright (c) 2026 Pierre Lindenbaum

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
The MIT License (MIT)
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.

*/

/*
Usage: delly sr [OPTIONS] -g <ref.fa> <sample1.sort.bam> <sample2.sort.bam> ...

Generic options:
  -? [ --help ]                       show help message
  -t [ --svtype ] arg (=ALL)          SV type to compute [DEL, INS, DUP, INV, 
                                      BND, ALL]
  -g [ --genome ] arg                 genome fasta file
  -x [ --exclude ] arg                file with regions to exclude
  -o [ --outfile ] arg                BCF output file
  -h [ --threads ] arg (=4)           number of threads

Discovery options:
  -q [ --map-qual ] arg (=1)          min. paired-end (PE) mapping quality
  -r [ --qual-tra ] arg (=20)         min. PE quality for translocation
  -s [ --mad-cutoff ] arg (=9)        insert size cutoff, median+s*MAD 
                                      (deletions only)
  -c [ --minclip ] arg (=25)          min. clipping length
  -z [ --min-clique-size ] arg (=2)   min. PE/SR clique size
  -m [ --minrefsep ] arg (=25)        min. reference separation
  -n [ --maxreadsep ] arg (=40)       max. read separation
  -p [ --max-reads ] arg (=20)        max. reads for consensus computation

Genotyping options:
  -v [ --vcffile ] arg                input VCF/BCF file for genotyping
  -u [ --geno-qual ] arg (=5)         min. mapping quality for genotyping
  -d [ --dump ] arg                   gzipped output file for SV-reads 
                                      (optional)
  -a [ --max-geno-count ] arg (=250)  max. number of reads aligned for SR 
                                      genotyping
*/

/*

Usage: delly cnv [OPTIONS] -g <genome.fa> <aligned.bam>

Generic options:
  -? [ --help ]                         show help message
  -g [ --genome ] arg                   genome file
  -x [ --exclude ] arg                  file with regions to exclude
  -q [ --quality ] arg (=10)            min. mapping quality
  -o [ --outfile ] arg                  BCF output file
  -c [ --covfile ] arg                  gzipped coverage file
  -u [ --segmentation ] arg             segmentation BED output file

CNV calling:
  -z [ --cnv-size ] arg (=1000)         min. CNV size
  -v [ --vcffile ] arg                  input CNV BCF file for re-genotyping
  --minclip arg (=25)                   min. clipping length
  --minrefsep arg (=30)                 min. reference separation
  --min-bp-support arg (=3)             min. split-read support
  --penalty arg (=3)                    segmentation penalty
  --cnv-merge arg (=0.25)               min. log2 ratio to separate CNVs
  --cnv-qual arg (=5)                   min. quality for PASS

Ploidy/purity correction:
  -m [ --mode ] arg (=germline)         CNV calling mode [germline|somatic]
  -y [ --ploidy ] arg (=2)              sample ploidy (number or auto)
  -p [ --purity ] arg (=1)              sample purity [0.1, 1]
  -b [ --snv-sites ] arg                common SNV sites in VCF/BCF format 
                                        (req. for -y auto)
  --ctrl-ploidy arg (=2)                control ploidy
  --haploid-chr arg                     haploid chromosomes, e.g. chrX,chrY

Read-depth windows:
  -w [ --window ] arg (=0)              window size in bp (0: automatic)
  --fraction-unique arg (=0.800000012)  uniqueness filter [0,1]
  --cnv-del-confirm arg (=1.5)          max. total-depth CN for DEL
  --cnv-del-ratio arg (=0.75)           total-depth ratio
  --basecov                             force base-level counting
  --fragmentcov                         force fragment-level counting
  --no-regional-gc                      disable broad GC correction


*/

process CALL_DELLY {
    tag "${meta.id}"
    label "process_single"
    afterScript "rm -rf TMP"
    conda "${moduleDir}/../../../conda/delly.yml"
    input:
		tuple val(meta1),path(fasta)
		tuple val(meta2),path(fai)
		tuple val(meta3),path(optional_exclude_bed)
		tuple val(meta4),path(optional_genotype_vcf),path(optional_genotype_vcf_tbi)
		tuple val(meta ),path(bam),path(bai)
    output:
         	tuple val(meta),path("*.bcf"),path("*.bcf.csi"),emit:vcf
		path("versions.yml"),emit:versions
    script:
    // delly2 call replaced with delly2 sr in recent version of delly
    def subcmd = task.ext.subcmd?:"sr"
		def args1  = task.ext.args1?:""
		def prefix = task.ext.prefix?:"${meta.id}"
	"""
	hostname 1>&2
	mkdir -p TMP
	export TMPDIR=\${PWD}/TMP
	export PATH=\${PWD}:\${PATH}

	delly ${subcmd} \\
		${args1} \\
		${subcmd=="cnv"?"":"--threads ${task.cpus}"} \\
		${optional_exclude_bed?"--exclude \"${optional_exclude_bed}\"":""} \\
		${optional_genotype_vcf?"--vcffile \"${optional_genotype_vcf}\"":""} \\
		--outfile "TMP/${prefix}.bcf" \\
		--genome "${fasta}" \\
		"${bam}" 1>&2

	mv -v TMP/${prefix}.* ./
	
cat << EOF > versions.yml
"${task.process}":
	delly2: \$(delly version 2>&1 | awk -F ':' '(NR==1) {print \$2}')
EOF
	"""

	stub:
		def prefix = task.ext.prefix?:"${meta.id}"
	"""
	touch ${prefix}.bcf ${prefix}.bcf.csi versions.yml
	"""
  }
