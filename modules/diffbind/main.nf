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
process DIFFBIND {
    label "process_single"
    tag "${meta.id}"
    afterScript "rm -rf TMP"
    conda "${moduleDir}/../../conda/diffbind.yml"

    input:
		tuple val(meta ),path(samplesheet)
		tuple val(meta2),path(r_code)
    output:
        tuple val(meta),path("*.png", arity: '1..*'),emit:png
		tuple val(meta),path("*.show.tsv"),optional:true,emit:show_tsv
        tuple val(meta),path("*.raw.bed.gz"),path("*.raw.bed.gz.tbi"),emit:raw
	    tuple val(meta),path("*.filtered.bed.gz"),path("*.filtered.bed.gz.tbi"),emit:filtered
        tuple val(meta),path("*.diffbind.log"),emit:log
		path("versions.yml"),emit:versions
    script:
        def parallel = "${task.ext.parallel}".toBoolean()
		def prefix = task.ext.prefix?:"${meta.id}"
        def fdr  = task.ext.fdr?:0.1
	    def fold = task.ext.fold?:1

	"""
	hostname 1>&2
	mkdir -p TMP
	export TMPDIR=\${PWD}/TMP


cat << 'EOF' > TMP/jeter.R
cpus <- ${task.cpus}
parallel <- ${parallel?"TRUE":"FALSE"}

prefix <- "${prefix}"
fdr <- ${fdr}
fold <- ${fold}

samplesheet <- read.csv( "${samplesheet}",h=TRUE ,sep="${samplesheet.name.endsWith(".csv")?",":"\t"}", stringsAsFactor = FALSE)
head(samplesheet)

EOF

cat "${r_code}" >> TMP/jeter.R

R --vanilla < TMP/jeter.R &>  "${prefix}.diffbind.log"


sed 's/^chrom/#chrom/' TMP/jeter1.bed |\\
	LC_ALL=C sort -t '\t' -T TMP -k1,1 -k2,2n -S ${task.memory.kilo} |\\
	bgzip > "${prefix}.raw.bed.gz"

tabix -f -p bed "${prefix}.raw.bed.gz"

sed 's/^chrom/#chrom/' TMP/jeter2.bed |\\
	LC_ALL=C sort -t '\t' -T TMP -k1,1 -k2,2n -S ${task.memory.kilo} |\\
	bgzip > "${prefix}.filtered.bed.gz"

tabix -f -p bed "${prefix}.filtered.bed.gz"


cat << EOF > versions.yml
"${task.process}":
	R: \$(R --version | head -n1)
    diffbind: \$( grep -m1 -F ">>> DiffBind" "${prefix}.diffbind.log" | tr -d '>' | tr -s ' ')
EOF
	"""

	stub:
		def prefix = task.ext.prefix?:"${meta.id}"
	"""
	touch  versions.yml ${prefix}.raw.bed.gz ${prefix}.raw.bed.gz.tbi ${prefix}.filtered.bed.gz ${prefix}.filtered.bed.gz.tbi
	"""
  }