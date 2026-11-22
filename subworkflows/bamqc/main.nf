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
include { MOSDEPTH                   } from '../../modules/mosdepth'
include { BEDTOOLS_SUBTRACT          } from '../../modules/bedtools/subtract'
include { SAMTOOLS_STATS             } from '../../modules/samtools/stats'
include { SAMTOOLS_FLAGSTATS         } from '../../modules/samtools/flagstats'
include { SAMTOOLS_IDXSTATS          } from '../../modules/samtools/bamidxstats'
include { BED_TO_INTERVAL_LIST       } from '../../modules/gatk/bed2intervallist'
include { COLLECT_MULTIPLE_METRICS   } from '../../modules/gatk/collectmultiplemetrics'
include { WGS_COVERAGE_PLOTTER       } from '../../modules/jvarkit/wgscoverageplotter'
include { parseBoolean               } from '../../modules/utils/functions.nf'


workflow BAM_QC {
take:
	metadata
	fasta
	fai
	dict
	bed /* meta, bed */
	bams /* meta, bam, bai */
main:
	versions_ch = channel.empty()
	reports_ch  = channel.empty()
	sample_sex_ch =  channel.empty()
	mosdepth_global = channel.empty()
	mosdepth_summary = channel.empty()
	mosdepth_regions = channel.empty()

	if(metadata.with_mosdepth==null) {
		exit(-1,"BAM_QC: undefined meta.with_mosdepth");
		}
	if(metadata.with_samtools_stats==null) {
		exit(-1,"BAM_QC: undefined meta.with_samtools_stats");
		}
	if(metadata.with_samtools_idxstats==null) {
		exit(-1,"BAM_QC: undefined meta.with_samtools_idxstats");
		}
	if(metadata.with_samtools_flagstats==null) {
		exit(-1,"BAM_QC: undefined meta.with_samtools_flagstats");
		}
	if(metadata.with_collect_metrics==null) {
		exit(-1,"BAM_QC: undefined meta.with_collect_metrics");
		}		
	if(metadata.with_depth_outliers==null) {
		exit(-1,"BAM_QC: undefined meta.with_depth_outliers");
		}		
	if(metadata.with_wgs_coverage_plotter ==null) {
		exit(-1,"BAM_QC: undefined meta.with_wgs_coverage_plotter");
		}		


	if(parseBoolean(metadata.with_mosdepth)) {

		dispatch1_ch = bams.combine(bed)
			.multiMap{meta1,bam,bai,meta2,bedf->
				bed: [meta2,bedf]
				bam: [meta1,bam,bai]
				} 

		/***************************************************
		*
		*  MOSDEPTH
		*
		*/
		MOSDEPTH(
			fasta,
			fai,
			dispatch1_ch.bed,
			dispatch1_ch.bam
			)
		versions_ch = versions_ch.mix(MOSDEPTH.out.versions)

		mosdepth_global  = MOSDEPTH.out.global_txt
		mosdepth_summary = MOSDEPTH.out.summary_txt
		mosdepth_regions = MOSDEPTH.out.regions_txt

		reports_ch = reports_ch
			.mix(mosdepth_global)
			.mix(mosdepth_summary)
			.mix(mosdepth_regions)

		/** concat summaries */
		MOSDEPTH_SUMMARY_ADD_SAMPLE_COLUMN(MOSDEPTH.out.summary_txt)
		MOSDEPTH_SUMMARY_MERGE(
			MOSDEPTH_SUMMARY_ADD_SAMPLE_COLUMN.out.summary
				.map{_meta,f->f}
				.collect()
				.map{f->[metadata,f.sort()]}
			)


		/** PLOT chrX / chrY */
		mosdepth_ch = mosdepth_summary.splitCsv(header:true,sep:'\t')
		
		ch1 = mosdepth_ch
			.filter{row->row[1].chrom.matches("(chr)?[XY]_region")}
			.map{row->[row[1].chrom.replaceAll("_region",""), row[0].id, (row[1].mean?:row[1].median)]}
			.branch{v->
				chrX: v[0].contains("X")
				chrY: v[0].contains("Y")
				}
		
		PLOT_CHR_XY(
			ch1.chrX.join(ch1.chrY, by:1) 
				.map{row->[row[0],row[2],row[4]]}//sample,depthX,depthY
				.map{row->row.join("\t")}
				.filter{row->!row.trim().isEmpty()} // when running tests
				.toSortedList()
				.filter{row->!row.isEmpty()} // when running tests
				.map{row->[[id:"xy"],row]}
			)
		versions_ch = versions_ch.mix(PLOT_CHR_XY.out.versions)

		sample_sex_ch = PLOT_CHR_XY.out.tsv
			.map{_meta,tsv->tsv}
			.splitCsv(header:true,sep:'\t')
			.map{row->row.plus(id:row.sample)}
			

		// depth [id, mean depth]
		depth_all  = mosdepth_ch
			.filter{row->row[1].chrom == "total_region"}
			.map{row->[row[0].id,(row[1].mean?:row[1].median)]}

		depth_chrX = mosdepth_ch
			.filter{row->row[1].chrom.matches("(chr)?X_region")}
			.map{row->[row[0].id,(row[1].mean?:row[1].median)]}

		depth_chrY = mosdepth_ch
			.filter{row->row[1].chrom.matches("(chr)?Y_region")}
			.map{row->[row[0].id,(row[1].mean?:row[1].median)]}

		_depth_ch = depth_all.join(depth_chrX,remainder: true)//id,dp,dpX
				.join(depth_chrY,remainder: true)//id,dp,dpX,dpY
				.map{row->[
					row[0],
					[
						depth:row[1],
						depthX:(row[2]==null?"":row[2]),
						depthY:(row[3]==null?"":row[3])
					]]}


		if(parseBoolean(metadata.with_depth_outliers)) {
			/** outliers of DEPTH */
			treshold_ch = channel.of(100,1000);

			ch1 = mosdepth_summary
				.combine(treshold_ch)
				.map{meta,summary,fold->[meta.id,meta.plus(treshold:fold),summary]}
				.join(bams.map{t->[t[0].id, t[0], t[1], t[2]]}, )
				.combine(bed)
				.map{_sample,meta1,summary,_meta2,bam,bai,_meta3,bed_file->[meta1,summary,bam,bai,bed_file]}
			

			DEPTH_OUTLIER(fasta,fai,ch1)
			versions_ch = versions_ch.mix(DEPTH_OUTLIER.out.versions)

			DEPTH_OUTLIER_MERGE_ALL_SAMPLES(DEPTH_OUTLIER.out.bed
				.map{meta,bed_file,_tbi->[[id:"outliers",treshold:meta.treshold],bed_file]}
				.groupTuple())
			versions_ch = versions_ch.mix(DEPTH_OUTLIER_MERGE_ALL_SAMPLES.out.versions)

			BEDTOOLS_SUBTRACT(
				bed.combine(DEPTH_OUTLIER_MERGE_ALL_SAMPLES.out.bed)
					.map{meta1,bed_file,meta2,tabix, _idx->[
					meta1.plus(treshold : meta2.treshold).plus(id:"subtract.${meta2.treshold}"),
					bed_file,
					tabix
					]})
			_bed_outliers = BEDTOOLS_SUBTRACT.out.bed
				.collect(flat:false)
				.filter{f->f.size()>0}
				.view()
				.map{row->
					def L= row.sort{a,b-> a[0].treshold <=> b[0].treshold}
					return L[0];
					}
			}
		
		}


	
  /***************************************************
   *
   *  SAMTOOLS STATS
   *
   */
   if(parseBoolean(metadata.with_samtools_stats)) {
    SAMTOOLS_STATS(fasta,fai,bed,bams)
	versions_ch = versions_ch.mix(SAMTOOLS_STATS.out.versions)
	reports_ch = reports_ch.mix(SAMTOOLS_STATS.out.stats)
	/*
	MAPQ_DIST(
		SAMTOOLS_STATS.out.stats
			.splitCsv(sep:'\t',header:false)
			.filter{_meta,row->row[0]=="MAPQ"}
			.map{meta,row->"${meta.id}\t${row[1]}\t${row[2]}"}
			.collectFile(name:"mapq.tsv",newLine:true,sort:true)
			.map{f->[[id:"${metadata.id}"],f]}
		)
	reports_ch = reports_ch.mix(MAPQ_DIST.out.multiqc)
	*/	
	}


   if(parseBoolean(metadata.with_samtools_idxstats)) {
	/***************************************************
	*
	*  SAMTOOLS IDXSTATS
	*
	*/
		SAMTOOLS_IDXSTATS(bams)
		versions_ch = versions_ch.mix(SAMTOOLS_IDXSTATS.out.versions)
		reports_ch = reports_ch.mix(SAMTOOLS_IDXSTATS.out.stats)
	}


	if(parseBoolean(metadata.with_samtools_flagstats)) {
	/***************************************************
	*
	*  SAMTOOLS FLAGSTATS
	*
	*/
		SAMTOOLS_FLAGSTATS(
			fasta,
			fai,
			bed,
			bams
			)
		versions_ch = versions_ch.mix(SAMTOOLS_FLAGSTATS.out.versions)
		reports_ch = reports_ch.mix(SAMTOOLS_FLAGSTATS.out.stats)
	}



  /***************************************************
   *
   *  GATK QC
   *
   */
   if(parseBoolean(metadata.with_collect_metrics)) {
	BED_TO_INTERVAL_LIST(
		dict,
		bed
		)
	versions_ch = versions_ch.mix(BED_TO_INTERVAL_LIST.out.versions)

	COLLECT_MULTIPLE_METRICS(
		fasta,
		fai,
		dict,
		[[:],[]],//refflat
		BED_TO_INTERVAL_LIST.out.interval_list,
		bams
		)
	versions_ch = versions_ch.mix(COLLECT_MULTIPLE_METRICS.out.versions)


	reports_ch = reports_ch
		.mix(COLLECT_MULTIPLE_METRICS.out.alignment_summary_metrics)
		.mix(COLLECT_MULTIPLE_METRICS.out.base_distribution_by_cycle_metrics)
		.mix(COLLECT_MULTIPLE_METRICS.out.insert_size_metrics)
		.mix(COLLECT_MULTIPLE_METRICS.out.quality_by_cycle_metrics)
		.mix(COLLECT_MULTIPLE_METRICS.out.quality_distribution_metrics)
   	}

  /***************************************************
   *
   *  WGS_COVERAGE_PLOTTER
   *
   */
   if(parseBoolean(metadata.with_wgs_coverage_plotter)) {
	WGS_COVERAGE_PLOTTER(
		fasta,
                fai,
                dict,
		bams
		)
	versions_ch = versions_ch.mix(WGS_COVERAGE_PLOTTER.out.versions)
	}


emit:
	versions = versions_ch
	multiqc = reports_ch
	mosdepth_global
	mosdepth_summary
	mosdepth_regions
	sample_sex_ch
}

process MAPQ_DIST {
label "process_single"
tag "${meta.id?:""}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta),path(f)
output:
	tuple val(meta),path("*_mqc.txt"),emit:multiqc
script:
	def _args1=task.ext.args1?:""
	def prefix=task.ext.prefix?:"${meta.id}.mapq"
"""
mkdir -p TMP

cut -f1 "${f}" | sort -V | uniq > TMP/samples.tsv
cut -f2 "${f}" | sort -n | uniq > TMP/qc.tsv

cat << EOF > TMP/jeter.tsv
# plot_type: "violin"
# section_name: "MAPQ distribution"
# description: "Fraction of reads having a given MAPQ for each samples"
EOF

echo -ne "Sample\t" >> TMP/jeter.tsv
paste -s -d '\t' TMP/qc.tsv   >> TMP/jeter.tsv

cat TMP/samples.tsv | while read S
do
	T=\$(awk -F '\t' -vS="\${S}" 'BEGIN{N=0;} (\$1==S) {N+=int(\$3);} END {print N;}' "${f}")
	echo -n "\${S}" >> TMP/jeter.tsv
	cat TMP/qc.tsv | while read Q
	do
		awk -F '\t' -vS="\${S}" -vQ="\${Q}" -vT="\${T}" '(\$1==S && \$2==Q) {printf("\t%f",int(\$3)/(T*1.0));} ' "${f}" >> TMP/jeter.tsv
	done
	echo >> TMP/jeter.tsv

done
mv TMP/jeter.tsv "${prefix}_mqc.txt"
"""
}



process PLOT_CHR_XY {
label "process_single"
tag "${meta.id?:""}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
   tuple val(meta),val(data)
output:
    tuple val(meta),path("*.tsv"),emit:tsv
	tuple val(meta),path("*.png"),emit:png
	path("versions.yml"),emit:versions
script:
    def prefix = task.ext.prefix?:"${meta.id?:"XY"}"
	def treshold  = task.ext.treshold?:10.0
	def treshold2 = task.ext.treshold2?:2.0
	def subtitle  = task.ext.subtitle?:"Treshold M/F : ${treshold}"
"""
mkdir -p TMP
cat << EOF > TMP/jeter.tsv
${data.join("\n")}
EOF

echo 'sample\tdpx\tdpy\tratio\tsex' > TMP/samples.sex.tsv


awk -F '\t' '{S="male";FX=(\$2*1.0);FY=(\$3*1.0); if(FX > (FY * ${treshold2} )) {S="ambigous"}; if(FX > (FY * ${treshold} )) {S="female"};printf("%s\t%s\t%s\\n",\$0,(FX<=0.0?".":(FY/FX)),S);}' TMP/jeter.tsv >> TMP/samples.sex.tsv


cat << '__EOF__' | R --vanilla
T1<-read.table("TMP/samples.sex.tsv",header = TRUE,sep="\t",comment.char="",stringsAsFactors=FALSE)
male <-T1[T1\$sex=="male",]
head(male)

female <-T1[T1\$sex=="female",]
head(female)

ambigous <-T1[T1\$sex=="ambigous",]
head(ambigous)


png("TMP/${prefix}.png")
plot(1,
        xlab="Depth chrX",
        ylab="Depth chrY",
        main="Sex guessed from Depth of Coverage.",
        sub="${subtitle}",
        xlim=c(0,max(T1\$dpx)),
        ylim=c(0,max(T1\$dpy))
        )

if ( nrow( ambigous ) > 0 ) {
    text(x = ambigous\$dpx, y = ambigous\$dpy, labels = ambigous\$sample , pos = 4 , cex = 0.5 , col= "green") 
    }

mc <- rgb(0,0,1.0,alpha=0.5)
points(x=male\$dpx,y=male\$dpy,type='p',col=mc,pch=16,
        xlim=c(0,max(T1\$dpx)),
        ylim=c(0,max(T1\$dpy))
        )

fc <- rgb(1.0,0,0,alpha=0.5)
points(x=female\$dpx,y=female\$dpy,type='p',col=fc,pch=16,
        xlim=c(0,max(T1\$dpx)),
        ylim=c(0,max(T1\$dpy))
        )

ac <- rgb(0.5,0.8,0.5,alpha=0.5)
points(x=ambigous\$dpx,y=ambigous\$dpy,type='p',col=ac,pch=16,
        xlim=c(0,max(T1\$dpx)),
        ylim=c(0,max(T1\$dpy))
        )


legend("topright",legend=c("male","female","ambigous"),title="Sex",pch=16,col=c(mc,fc,ac)) 
dev.off()
__EOF__

mv TMP/samples.sex.tsv ./${prefix}.tsv
mv TMP/${prefix}.png ./

touch versions.yml
"""

stub:
"""
touch versions.yml
touch ${meta.id}.tsv
touch ${meta.id}.png
"""
}


process DEPTH_OUTLIER {
label "process_single"
tag "${meta.id?:""} ${meta.treshold}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
   tuple val(meta1),path(fasta)
   tuple val(meta2),path(fai)
   tuple val(meta),path(summary),path(bam),path(bai),path(optional_bed)
output:
	tuple val(meta),path("*.bed.gz"),path("*.tbi"),optional:true,emit:bed
	path("versions.yml"),emit:versions
script:
	def treshold = (meta.treshold as double)
	def prefix = task.ext.prefix?:"${meta.id}_t${treshold}"
"""
mkdir -p TMP

awk -F '\t' '(\$1!="total_region" && \$1 ~ /_region\$/) ' "${summary}" |\\
	cut -f1,4 |\\
	sed 's/_region//' | while read CONTIG DEPTH
	do

		if ${optional_bed?true:false}
		then
			awk -F '\t' -vC="\${CONTIG}" '\$1==C' "${optional_bed}" > TMP/capture.bed
			if ! test -s TMP/capture.bed
			then
				echo "\${CONTIG}\t0\t1" > TMP/capture.bed
			fi
		fi

		samtools view --uncompressed -F 3844  -T "${fasta}" "${bam}" "\${CONTIG}" |\\
			samtools depth  ${optional_bed?"-b TMP/capture.bed":""} '-' |\\
			awk -F '\t' -vDP="\${DEPTH}" '(int(\$3) > ${treshold}*DP ) {printf("%s\t%d\t%s\t%s\\n",\$1,int(\$2)-1,\$2,\$3);}' |\\
			bedtools merge -c 4 -o median >> TMP/jeter.bed
	done

if test -s TMP/jeter.bed
then
	sort -T TMP -t '\t' -k1,1 -k2,2n TMP/jeter.bed | bgzip > TMP/jeter.bed.gz
	tabix -f -p bed TMP/jeter.bed.gz
	mv TMP/jeter.bed.gz ${prefix}.bed.gz
	mv TMP/jeter.bed.gz.tbi ${prefix}.bed.gz.tbi
fi

touch versions.yml
"""

stub:
"""
touch versions.yml
touch ${meta.id}.${meta.treshold}.bed.gz
touch ${meta.id}.${meta.treshold}.bed.gz.tbi
"""
}



process DEPTH_OUTLIER_MERGE_ALL_SAMPLES {
label "process_single"
tag "${meta.id?:""} ${meta.treshold}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
   tuple val(meta),path("BED/*")
output:
	tuple val(meta),path("*.bed.gz"),path("*.tbi"),emit:bed
	path("versions.yml"),emit:versions
script:
	def treshold = (meta.treshold as double)
	def prefix = task.ext.prefix?:"${meta.id}_t${treshold}"
"""
mkdir -p TMP

bedtools multiinter  -i `find BED/ -name "*.bed.gz"`| bgzip > TMP/jeter.bed.gz
tabix -f -p bed TMP/jeter.bed.gz

mv TMP/jeter.bed.gz "${prefix}.bed.gz"
mv TMP/jeter.bed.gz.tbi "${prefix}.bed.gz.tbi"


touch versions.yml
"""


stub:
"""
touch versions.yml
touch ${meta.id}.${meta.treshold}.bed.gz
touch ${meta.id}.${meta.treshold}.bed.gz.tbi
"""
}



process MOSDEPTH_SUMMARY_ADD_SAMPLE_COLUMN {
label "process_single"
tag "${meta.id?:""}"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
   tuple val(meta),path(summary)
output:
	tuple val(meta),path("*.txt"),emit:summary
script:
	def prefix = task.ext.prefix?:"${meta.id}.sample.summary.txt"
	def awk_expr = task.ext.awk_expr?:"(1==1)"
"""
awk -F '\t' '(NR==1) {printf("%s\t%s\\n", "#sample",\$0);next;} (${awk_expr}) {printf("%s\t%s\\n","${meta.id}",\$0);}' '${summary}' > ${prefix}.txt
"""
}

process MOSDEPTH_SUMMARY_MERGE {
label "process_single"
tag "${meta.id?:""}"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
   tuple val(meta),path(summaries)
output:
	tuple val(meta),path("*.txt"),emit:summary
script:
	def prefix = task.ext.prefix?:"${meta.id}.samples.summary.txt"
"""
head -n1 "${summaries[0]}" > ${prefix}.txt

cat << EOF | sort > jeter.list
${summaries.join("\n")}
EOF

xargs -a jeter.list -n 1 awk '(\$1!="#sample")' >> ${prefix}.txt

rm jeter.list
"""
}
