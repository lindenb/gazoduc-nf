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
include {runOnComplete               } from '../../modules/utils/functions.nf'
include { assertKeyExistsAndNotEmpty }  from '../../modules/utils/functions.nf'
include { parseBoolean               }  from '../../modules/utils/functions.nf'
include { isBlank                    }  from '../../modules/utils/functions.nf'
include { removeCommonSuffixes       }  from '../../modules/utils/functions.nf'
include { DIFFBIND as APPLY_DIFFBIND }  from '../../modules/diffbind'
include { GHOSTSCRIPT_MERGE          } from '../../modules/gs/merge'
include { ZIP                        } from '../../modules/utils/zip'
include { MULTIQC                    } from '../../modules/multiqc'
include { COMPILE_VERSIONS           } from '../../modules/versions/main.nf'




workflow {
		versions = channel.empty()
		multiqc = channel.empty()
		to_zip = channel.empty()
		if(params.samplesheet==null) {
			exit(-1,"undefined samplesheet")
			}

		rows1_ch = channel.fromPath("${params.samplesheet}")
			.splitCsv(header:true, sep:'\t')
			.map{T->assertKeyExistsAndNotEmpty(T,"bam")}
			.map{T->assertKeyExistsAndNotEmpty(T,"peaks")}
			.map{T->assertKeyExistsAndNotEmpty(T,"condition")}
			.map{T->assertKeyExistsAndNotEmpty(T,"replicate")}
			.map{T->
				if(isBlank(T.peak_caller)) {
					return T.plus(peak_caller:"narrow")
					}
				return T;
				}
			.map{T->
				if(isBlank(T.tissue)) {
					return T.plus(tissue:"NA")
					}
				return T;
				}
			.map{T->
				if(isBlank(T.factor)) {
					return T.plus(factor:"NA")
					}
				return T;
				}
			.map{T->
				if(isBlank(T.id)) {
					return T.plus(id:T.bam.md5())
					}
				return T;
				}
			.map{T->
				if(isBlank(T.bai)) {
					return T.plus(bai:"${T.bam}.bai")
					}
				return T;
				}
			.map{T->
				if(isBlank(T.sample)) {
					return T.plus(sample:"${removeCommonSuffixes(file("${T.bam}",checkIfExists:true).name)}")
					}
				return T;
				}
		


		
		if(parseBoolean(params.downsample)) {
			bams_ch = rows1_ch.map{T->[T,file("${T.bam}"),file("${T.bai}")]}

			SAMTOOLS_IDXSTATS(bams_ch)
			
			
			idxstats_ch = SAMTOOLS_IDXSTATS.out.count
				.splitText()
                .map{meta,row->[meta,(row as long)]}

			min_count_reads = idxstats_ch.map{_meta,c->c}.min()

			bams_ch = bams_ch
				.join(idxstats_ch)
				.map{meta,bam,bai,count_r->[meta.plus("countReads":count_r),bam,bai]}
				.combine(min_count_reads)
				.map{meta1,bam,bai,min_c->[meta1.plus("minCountReads":min_c),bam,bai]}
		
			DOWNSAMPLE_BAM(bams_ch)

			rows1_ch = 
					DOWNSAMPLE_BAM.out.bam
						.combine(rows1_ch)
						.filter{meta1,_bam,_bai,meta2->meta1.id == meta2.id}
						.filter{_meta1,fbam,fbai,meta2->meta2.plus([bam:"${fbam}",bai:"${fbai}"])}
			}
	
		rows2_ch = channel.empty()
		/**
		 * find all pairs of condition, and run diffbind for each pair
		 */
		if(parseBoolean(params.with_condition_pairs)) {
			all_conditions_ch = rows1_ch
				.map{t->t.condition}
				.unique()

			all_conditions_ch
				.count()
				.filter{c->c<=1}
				.subscribe{c->error(" number of conditions should be >1 but got ${c}")}

			rows2_ch = rows2_ch.mix(
				all_conditions_ch
					.combine(all_conditions_ch)
					.filter{C1,C2->C1.compareTo(C2)<0}
					.combine(rows1_ch)
					.filter{C1,C2,row->row.condition==C1 || row.condition==C2}
					.map{C1,C2,row->[[C1,C2],row]}
					.groupTuple()
					.map{C1C2,rows->[[id:"${C1C2[0]}_vs_${C1C2[1]}"],rows.sort{A,B->A.id <=> B.id}]}
				)
			}
		/**
		 * process all condition in the same call
		 */
		if(parseBoolean(params.with_condition_pairs)) {
			rows2_ch = rows2_ch.mix(
				rows1_ch
					.collect()
					.map{rows->[[id:"all_conditions"],rows.sort{A,B->A.id <=> B.id}]}
				)
			}

		
		MAKE_SAMPLESHEET(rows2_ch)
		to_zip = to_zip.mix(MAKE_SAMPLESHEET.out.samplesheet.map{_meta,f->f})

		rcode = [[id:"rcode"],file("${moduleDir}/../../modules/diffbind/diffbind.R", checkIfExists:true)]

		APPLY_DIFFBIND(
			MAKE_SAMPLESHEET.out.samplesheet,
			rcode
			)
		versions = versions.mix(APPLY_DIFFBIND.out.versions)
		to_zip = to_zip.mix(APPLY_DIFFBIND.out.png.flatMap{_meta,f->f})
		to_zip = to_zip.mix(APPLY_DIFFBIND.out.raw.map{_meta,f->f})

		multiqc = multiqc.mix(APPLY_DIFFBIND.out.png.flatMap{_meta,f->f}.map{f->[[id:"x"],f]})

		FILTER_DIFFBIND(APPLY_DIFFBIND.out.raw)
		versions = versions.mix(FILTER_DIFFBIND.out.versions)
		to_zip = to_zip.mix(FILTER_DIFFBIND.out.bed.map{_meta,f,_tbi->f})
		
		/**
		 * plot peaks 
		 */
		if(parseBoolean(params.with_plot)) {
			bams_ch = rows1_ch
				.filter{row->!isBlank(row.bam)}
				.map{T->["${T.sample}","${T.condition}","${T.bam}","${T.bai}"].join("\t")}
				.collect(flat:false)
				.map{a->[a.sort()]} //wrap into another array for combine below


			intervals_ch = FILTER_DIFFBIND.out.bed
				.map{meta,fbed,_tbi->[meta,fbed]}
				.splitCsv(sep:'\t',header:true)
				.map{meta,row->[[contig:row["#chrom"],start:(row.start as int), end: (row.end as int)],[comparaison:meta.id,fdr:(row.FDR as double),fold:row.fold as double]]}
				.groupTuple()
				.map{k,v->[k.plus(id:"${k.contig}_${k.start}_${k.end}"),v.sort{A,B->B.fold<=>A.fold}[0]]}
				.combine(bams_ch)

			
			PLOT_PEAKS(
				intervals_ch,
				[[id:"rcode"],file("${moduleDir}/plot.coverage.R",checkIfExists:true)]
				)
			versions = versions.mix(PLOT_PEAKS.out.versions)
			

			GHOSTSCRIPT_MERGE(
				PLOT_PEAKS.out.pdf
					.map{_meta,pdf->pdf}
					.collect()
					.map{files->[[id:"coverage"],files.sort()]}
				)
			versions = versions.mix(GHOSTSCRIPT_MERGE.out.versions)


			to_zip = to_zip.mix(GHOSTSCRIPT_MERGE.out.pdf.map{_meta,f->f})
			}

		


		

	COMPILE_VERSIONS(versions.collect().map{t->t.sort()})
	to_zip = to_zip.mix(COMPILE_VERSIONS.out.multiqc)

	ZIP( to_zip.collect().map{f->[[id:"diffbind"],f.sort()]} )

	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc.map{_meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[[id:"diffbind"],files.sort()]}
		)
		
	runOnComplete(workflow)
	}

process SAMTOOLS_IDXSTATS {
tag "${meta.id}"
label "process_single"

input:
	tuple val(meta),path(bam),path(bai)
output:
	tuple val(meta),path("*.count.txt"),emit:count
script:
	def prefix=task.ext.prefix?:"${meta.id}"
"""
hostname 1>&2
set -o pipefail

samtools idxstats --threads ${task.cpus} "${bam}" |\\
	awk -F '\t' 'BEGIN {N=0;} (\$1 ~ /^(chr)?[0-9]+/) {N+=int(\$3);} END {printf("%d",N);}' > ${prefix}.count.txt
"""
}

process DOWNSAMPLE_BAM {
label "process_single"
tag "${meta.id}"

input:
	tuple val(meta),path(bam),path(bai)
output:
	tuple val(meta),path("*.bam"),path("*.bai"),emit:bam
script:
	def factor = meta.countReads> meta.minCountReads ? " -s "+(meta.minCountReads/( meta.countReads as double) ) : ""
	def prefix= task.ext.prefix?:"${meta.id}"
"""
hostname 1>&2
set -o pipefail

samtools view ${factor} --threads ${task.cpus} --write-index  -O BAM -o "${prefix}.bam##idx##${prefix}.bam.bai" "${bam}"
"""
}



process MAKE_SAMPLESHEET {
label "process_single"
tag "${meta} N=${rows.size()}"
afterScript "rm -rf TMP"
input:
	tuple val(meta),val(rows)
output:
	tuple val(meta),path("*.tsv"),emit:samplesheet
script:
	def prefix=task.ext.prefix?:"${meta.id}."
"""
mkdir -p TMP


cat << EOF | paste -s -d '\t' > ${prefix}samplesheet.tsv
sampleId
Peaks
PeakCaller
bamReads
Tissue
Condition
QC
Factor
Replicate
EOF


cat << __EOF__ | sort -T TMP -t '\t' -k1,1 >> "${prefix}samplesheet.tsv"
${rows.collect{t->[
	t.sample,
	t.peaks,
	(t.peak_caller?:"narrow"),
	t.bam,
	(t.tissue?:"NA"),
	t.condition,
	(t.qc?:"NA"),
	(t.factor?:"NA"),
	(t.replicate)
	].join("\t")}.join("\n")}
__EOF__
"""
}

process FILTER_DIFFBIND {
label "process_single"
tag "${meta.id}"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta),val(tsv)
output:
	tuple val(meta),path("*.bed.gz"),path("*.bed.gz.tbi"),emit:bed
	path("versions.yml"),emit:versions
script:
	def fdr = task.ext.fdr?:0.05
	def fold = task.ext.fold?:1.0
	def prefix = task.ext.prefix?:"${meta.id}.FDR_${fdr}_FOLD_${fold}"
"""
mkdir -p TMP

cat << 'EOF' > TMP/jeter.R
df <- read.csv( "${tsv}",h=TRUE ,sep="${tsv.name.endsWith(".csv") || tsv.name.endsWith(".csv.gz")?",":"\t"}", stringsAsFactor = FALSE)
head(df)


## Selecting based on asb(fold change) and false discovery rate
df_select <- df[which(abs(df\$fold) >= ${fold}),]
  
df_select <- df_select[which(df_select\$FDR <= ${fdr}),]
  
write.table(df_select,file= "TMP/jeter1.bed", quote=F, row.names=F, col.names=T, sep="\t")


EOF

R --vanilla < TMP/jeter.R 1>&2 

sed 's/^chrom/#chrom/' TMP/jeter1.bed |\\
	LC_ALL=C sort -t '\t' -T TMP -k1,1 -k2,2n -S ${task.memory.kilo} |\\
	bgzip > "${prefix}.filter.bed.gz"

tabix -f -p bed "${prefix}.filter.bed.gz"


cat << EOF > versions.yml
"${task.process}":
	R: \$(R --version | head -n1)
EOF
"""
}


process PLOT_PEAKS {
label "process_single"
tag "${meta1.contig}:${meta1.start}-${meta1.end} N=${L.size()}"
conda "${moduleDir}/../../conda/bioinfo.02.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1),val(meta2),val(L)
	tuple val(meta3),path(rcode)
output:
	tuple val(meta1),path("*.pdf"),emit:pdf
	path("versions.yml"),emit:versions
script:
	def chromStart = (meta1.start as int)
	def chromEnd = (meta1.end as int)
	def len = 1 + chromEnd - chromStart
	def xStart = java.lang.Math.max(1,chromStart - len)
	def xEnd = java.lang.Math.max(1,chromEnd+len)
	def prefix = task.ext.prefix?:"${meta1.id}"
"""
hostname 1>&2
set -o pipefail

mkdir -p TMP

cat << EOF > TMP/jeter.tsv
${L.join("\n")}
EOF

i=1
cut -f 3 TMP/jeter.tsv | while read BAM
do
	samtools depth --threads ${task.cpus} -a -r "${meta1.contig}:${xStart}-${xEnd}" "\${BAM}" |\\
		cut -f2,3 > TMP/depth.\${i}.txt

	i=\$((i+1))
done

head TMP/jeter.tsv 1>&2

cat ${rcode} |\\
	sed 's%__SAMPLESHEET__%TMP/jeter.tsv%' |\\
	sed 's/__TITLE__/${meta2.comparaison} FDR=${meta2.fdr} FOLD=${meta2.fold}/g' |\\
	sed 's/__CHROM__/${meta1.contig}/g' |\\
	sed 's/__START__/${chromStart}/' |\\
	sed 's/__END__/${chromEnd}/' |\\
	sed 's/__XSTART__/${xStart}/' |\\
	sed 's/__XEND__/${xEnd}/' > TMP/jeter.R

R --vanilla < TMP/jeter.R

mv -v TMP/jeter.pdf "${prefix}.pdf"

cat << EOF > versions.yml
"${task.process}":
	R: \$(R --version | head -n1)
    samtools: "\$(samtools version | awk '(NR==1) {print \$NF;}')"
EOF
"""
}


