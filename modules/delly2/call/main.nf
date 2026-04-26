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

(/micromamba/lindenbaum-p@univ-nantes.fr/envs/nextflow-envs/env-98e21782f157950c4fe214511a437dc6) [lindenbaum-p@univ-nantes.fr@nautilus-devel-001 20260424.ultrarares.delly]$ delly call

Usage: delly call [OPTIONS] -g <ref.fa> <sample1.sort.bam> <sample2.sort.bam> ...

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
		def args1  = task.ext.args1?:""
		def prefix = task.ext.prefix?:"${meta.id}"
	"""
	hostname 1>&2
	mkdir -p TMP
	export TMPDIR=\${PWD}/TMP
	export PATH=\${PWD}:\${PATH}

	delly call \\
		${args1} \\
		--threads ${task.cpus} \\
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
