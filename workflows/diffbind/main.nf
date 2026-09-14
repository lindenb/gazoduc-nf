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

def LOAD_DIFFBIND() {
	return """


	"""
	}


workflow {
		versions = channel.empty()

		if(params.samplesheet==null) {
			exit(-1,"undefined samplesheet")
			}

		rows1_ch = channel.fromPath("${params.samplesheet}")
			.splitCsv(header:true, sep:'\t')
			.map{T->assertKeyExistsAndNotEmpty(T,"bam")}
			.map{T->assertKeyExistsAndNotEmpty(T,"peaks")}
			.map{T->assertKeyExistsAndNotEmpty(T,"condition")}
			.map{T->assertKeyExistsAndNotEmpty(T,"replicate")}
			.map{T->assertKeyExistsAndNotEmpty(T,"tissue")}
			.map{T->assertKeyExistsAndNotEmpty(T,"factor")}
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
					return T.plus(sample:"${removeCommonSuffixes(file("${T.bam}").name)}")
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

			downsample_bam_ch = 
					DOWNSAMPLE_BAM.out.bam
						.combine(rows1_ch)
						.filter{meta1,_bam,_bai,meta2->meta1.id == meta2.id}
						.filter{_meta1,fbam,fbai,meta2->meta2.plus([bam:"${fbam}",bai:"${fbai}"])}
			}
		else
			{
			downsample_bam_ch = rows1_ch
			}

		

		
		DBA_LOAD(
				downsample_bam_ch
					.collect()
					.map{t->[[id:"dba"],t.sort{A,B->A.id <=> B.id}]}
				)
		versions = versions.mix(DBA_LOAD.out.versions)
		
		DBA_COUNT(DBA_LOAD.out.rdata)
		versions = versions.mix(DBA_COUNT.out.versions)

		PLOT_DBA(
			DBA_LOAD.out.rdata.map{meta,f->[meta.plus(id:"OccupancyAnalysis"),f]}
				.mix(DBA_COUNT.out.rdata.map{meta,f->[meta.plus(id:"ClusteringAffinity"),f]})
			)
		versions = versions.mix(PLOT_DBA.out.versions)

		PLOT_PCA(DBA_COUNT.out.rdata)
		versions = versions.mix(PLOT_PCA.out.versions)


		DBA_NORM(DBA_COUNT.out.rdata)
		versions = versions.mix(DBA_NORM.out.versions)


		DBA_CONTRAST(DBA_NORM.out.rdata)
		versions = versions.mix(DBA_CONTRAST.out.versions)


		DBA_ANALYZE(DBA_CONTRAST.out.rdata)
		versions = versions.mix(DBA_CONTRAST.out.versions)

		DBA_REPORT(DBA_ANALYZE.out.rdata)
		versions = versions.mix(DBA_REPORT.out.versions)

		if("A"=="B") {
				/*
		


		


	
		pca_ch = 


		norm_ch = 
		contrast_ch = DBA_CONTRAST(norm_ch.output)
		analyze_ch = DBA_ANALYZE(contrast_ch.output)
		report_ch = DBA_REPORT(analyze_ch.output)
		

		

		plot_peaks_ch  = PLOT_PEAKS(
			rows1_ch.filter{t->t.containsKey("bigWig")}
				.map{T->[(T.SampleID+" "+(T.ncbiSrs?:"")+" "+(T.ncbiSrx?:"")).trim().replace(' ','_'), T.Condition, T.bigWig].join("\t")}.collect(),
			report_ch.filtered.splitCsv(header:true,sep:'\t')
			)

		occupancy_ch = plot_dba_ch.output.filter{F->F.name.contains("OccupancyAnalysis")}
		affinity_ch = plot_dba_ch.output.filter{F->F.name.contains("ClusteringAffinity")}

		pdf_ch = MERGE_PDFS(plot_peaks_ch.output.collect())

		README(
			dba1.samplesheet,
			occupancy_ch,
			affinity_ch,
			pca_ch.output,
			analyze_ch.ma,
			analyze_ch.boxplot,
			report_ch.output,
			pdf_ch.output
			)

		
		*/
		}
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



process DBA_LOAD {
label "process_single"
tag "N=${rows.size()}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/diffbind.yml"
input:
	tuple val(meta),val(rows)
output:
	tuple val(meta),path("dba_DBA.RData"),emit:rdata
	tuple val(meta),path("*.tsv"),emit:samplesheet
	path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"${meta.id}"
"""
mkdir -p TMP


cat << EOF | paste -s -d '\t' > TMP/samplesheet.tsv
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


cat << __EOF__ | sort -T TMP -t '\t' -k1,1 >> TMP/samplesheet.tsv
${rows.collect{t->[
	t.sample,
	t.peaks,
	(t.PeakCaller?:"narrow"),
	t.bam,
	(t.tissue?:"NA"),
	t.condition,
	(t.QC?:"NA"),
	(t.factor?:"NA"),
	(t.replicate)
	].join("\t")}.join("\n")}
__EOF__

cat << '__EOF__' > TMP/jeter.R
library(DiffBind)

samplesheet = read.csv("TMP/samplesheet.tsv",h=TRUE ,sep="\t", stringsAsFactor = FALSE)
head(samplesheet)

DBA <- dba(sampleSheet=samplesheet)
dba.save(DBA, file='DBA', dir='.', pre='dba_', ext='RData')
__EOF__

R --vanilla < TMP/jeter.R

mv TMP/samplesheet.tsv ./${prefix}samplesheet.tsv

cat << EOF > versions.yml
${task.process}:
	R: \$(R --version | head -n1)
EOF
"""
}

process PLOT_DBA {
label "process_single"
tag "${meta.id}"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta),path("dba.RData")
output:
	tuple val(meta),path("*.png"),emit:png
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}"
	def title = task.ext.title?:"${meta.id}"
"""
mkdir -p TMP


cat << '__EOF__' > TMP/jeter.R
library(DiffBind)

DBA <- dba.load(file='dba', dir='.', pre='', ext='RData')
png("${prefix}_mqc.png",width= 840, height = 840)
plot(DBA,
	main="${title}",
	cexRow = 1.4,
	cexCol = 1.4
	)
dev.off()
__EOF__

R --vanilla < TMP/jeter.R

cat << EOF > versions.yml
${task.process}:
	R: \$(R --version | head -n1)
EOF
"""
}

/**

The next step is to calculate a binding matrix with scores based on read counts for every
sample (affinity scores), rather than confidence scores for only those peaks called in a specific
sample (occupancy scores).

*/
process DBA_COUNT {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta),path("dba.RData")
output:
	tuple val(meta),path("*.RData"),emit:rdata
	path("versions.yml"),emit:versions
script:
	def parallel =  task.ext.parallel
	// https://support.bioconductor.org/p/9147145/

"""
mkdir -p TMP

cat << '__EOF__' > TMP/jeter.R
library(DiffBind)
DBA <- dba.load(file='dba', dir='.', pre='', ext='RData')
#  logical indicating if counting and analysis operations should be run in parallel using multicore by default.
DBA\$config\$RunParallel <- ${parallel?"TRUE":"FALSE"}
#  number of cores to use when performing multi-core parallel processing.
DBA\$config\$cores <- ${task.cpus}
DBA <- dba.count(DBA , bParallel=${parallel?"TRUE":"FALSE"})
dba.save(DBA, file='DBA', dir='.', pre='dba_count_', ext='RData')
__EOF__

R --vanilla < TMP/jeter.R

cat << EOF > versions.yml
${task.process}:
	R: \$(R --version | head -n1)
EOF
"""
}



process PLOT_PCA {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta),path("dba.RData")
output:
	tuple val(meta),path("*.png"),emit:png
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"PCA_CONDITION"
"""
mkdir -p TMP


cat << '__EOF__' > TMP/jeter.R
library(DiffBind)
DBA <- dba.load(file='dba', dir='.', pre='', ext='RData')
png("${prefix}_mqc.png", width= 840, height = 840)
dba.plotPCA(DBA,
	attributes=DBA_CONDITION,
	title="Condition"
	)
dev.off()
__EOF__

R --vanilla < TMP/jeter.R 1>&2

cat << EOF > versions.yml
${task.process}:
	R: \$(R --version | head -n1)
EOF
"""
}

/**
The next step is to tell DiffBind how the data are to be normalized.

*/
process DBA_NORM {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"
input:
       tuple val(meta),path("dba.RData")
output:
       tuple val(meta),path("*.RData"),emit:rdata
       path("versions.yml"),emit:versions
script:
"""
mkdir -p TMP


cat << '__EOF__' > TMP/jeter.R
library(DiffBind)
DBA <- dba.load(file='dba', dir='.', pre='', ext='RData')
DBA <- dba.normalize(DBA)
dba.save(DBA, file='DBA', dir='.', pre='dba_norm_', ext='RData')
__EOF__

R --vanilla < TMP/jeter.R 1>&2

cat << EOF > versions.yml
${task.process}:
	R: \$(R --version | head -n1)
EOF
"""
}


/**  Sets up contrasts for differential binding affinity analysis  */
process DBA_CONTRAST {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"
input:
       tuple val(meta),path("dba.RData")
output:
      	tuple val(meta),path("dba_contrast_DBA.RData"),emit:rdata
	tuple val(meta),path("show.tsv"),optional:true,emit:show
	path("versions.yml"),emit:versions
script:
	/**  By default, dba.contrast won't create contrasts with less than 3 members in each group.  The easiest solution is to set minMembers=2 when calling dba.contrast */
	def minMembers= task.ext.minMembers?:2
	def categories = task.ext.categories?:"DBA_CONDITION"
"""
mkdir -p TMP

cat << '__EOF__' > TMP/jeter.R
library(DiffBind)
DBA <- dba.load(file='dba', dir='.', pre='', ext='RData')
DBA <- dba.contrast(DBA , categories = ${categories}, minMembers=${minMembers})

df <- dba.show(DBA, bContrasts = TRUE)

if(!is.null(df)) {
	head(df)
	write.table(df,file= "show.tsv", quote=F, row.names=F, col.names=T, sep="\t")
	}


dba.save(DBA, file='DBA', dir='.', pre='dba_contrast_', ext='RData')
__EOF__

R --vanilla < TMP/jeter.R 1>&2

cat << EOF > versions.yml
${task.process}:
	R: \$(R --version | head -n1)
EOF
"""
}

process DBA_ANALYZE {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta),path("dba.RData")
output:
        tuple val(meta),path("*.RData"),emit:rdata
	tuple val(meta),path("ma_mpqc.png"),optional:true,emit:ma
	tuple val(meta),path("box_mqc.png"),optional:true,emit:boxplot
	tuple val(meta),path("venn_mqc.png"),optional:true,emit:venn
	path("versions.yml"),emit:versions
script:
"""
mkdir -p TMP

cat << '__EOF__' > TMP/jeter.R
library(DiffBind)
DBA <- dba.load(file='dba', dir='.', pre='', ext='RData')

DBA <- dba.analyze(DBA , method=c(DBA_DESEQ2))


DBA

printErr <- function(e) {
	cat("An error occured", conditionMessage(e), "\\n")
	NA
	}

printWarn <- function(e) {
	cat("An error occured", conditionMessage(e), "\\n")
	NA
	}

tryCatch({
	png("venn_mqc.png")
	dba.plotVenn(DBA,contrast=1,method=DBA_DESEQ2)
	dev.off()
	},error = printErr, warning = printWarn)


tryCatch({
	png("ma_mqc.png")
	dba.plotMA(DBA,contrast=1,method=DBA_DESEQ2)
	dev.off()
	},error = printErr, warning = printWarn)

tryCatch({
	png("box_mqc.png")
	dba.plotBox(DBA,contrast=1,method=DBA_DESEQ2)
	dev.off()
	},error = printErr, warning = printWarn)



dba.save(DBA, file='DBA', dir='.', pre='dba_analyze_', ext='RData')
__EOF__

R --vanilla < TMP/jeter.R  &>  diffbind.log

cat << EOF > versions.yml
${task.process}:
	R: \$(R --version | head -n1)
EOF
"""
}

process DBA_REPORT {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/diffbind.yml"
afterScript "rm -rf TMP"

input:
	tuple val(meta),path("dba.RData")	
output:
	tuple val(meta),path("raw.bed.gz"),path("raw.bed.gz.tbi"),emit:raw
	tuple val(meta),path("filtered.bed.gz"),path("filtered.bed.gz.tbi"),emit:filtered
	path("versions.yml"),emit:versions
script:
	def fdr  = task.ext.fdr?:0.1
	def fold = task.ext.fold?:1
"""
mkdir -p TMP

cat << '__EOF__' > TMP/jeter.R
library(DiffBind)
DBA <- dba.load(file='dba', dir='.', pre='', ext='RData')
DBA.report <- dba.report(DBA , th = 1, bCalled=TRUE, method=DBA_DESEQ2)
DBA.report <- sort(DBA.report)

head(DBA.report)


  df <- data.frame(chrom=seqnames(DBA.report),
                   start=start(DBA.report)-1,
                   end=end(DBA.report),
                   name=c(paste0("peak",1:length(DBA.report))),
                   scores=c(rep("0", length(DBA.report))),
                   strands=c(rep(".", length(DBA.report))),
                   conc = DBA.report\$Conc,
                   conc_condition1=mcols(DBA.report)[,2],
                   conc_condition2=mcols(DBA.report)[,3],
                   fold = DBA.report\$Fold,
                   p_value = DBA.report\$"p-value",
                   FDR = DBA.report\$FDR
  		)

  
  write.table(df,file = "TMP/jeter1.bed", quote=F, col.names=T, row.names = F, sep="\t")
  
  ###Selecting based on asb(fold change) > 1 and FDR < 1%
  df_select <- df[which(abs(df\$fold) >= ${fold}),]
  
  df_select <- df_select[which(df_select\$FDR <= ${fdr}),]
  
  write.table(df_select,file= "TMP/jeter2.bed", quote=F, row.names=F, col.names=T, sep="\t")


__EOF__

R --vanilla < TMP/jeter.R 1>&2

sed 's/^chrom/#chrom/' TMP/jeter1.bed |\\
	LC_ALL=C sort -t '\t' -T TMP -k1,1 -k2,2n -S ${task.memory.kilo} |\\
	bgzip > "raw.bed.gz"

tabix -f -p bed raw.bed.gz

sed 's/^chrom/#chrom/' TMP/jeter2.bed |\\
	LC_ALL=C sort -t '\t' -T TMP -k1,1 -k2,2n -S ${task.memory.kilo} |\\
	bgzip > "filtered.bed.gz"

tabix -f -p bed filtered.bed.gz


cat << EOF > versions.yml
${task.process}:
        R: \$(R --version | head -n1)
EOF

"""
}


process PLOT_PEAKS {
tag "${row.chrom}:${row.start}-${row.end} N=${L.size()}"
afterScript "rm -rf TMP"
input:
	val(L)
	val(row)
output:
	path("${row.chrom}_${row.start}_${row.end}.pdf"),emit:output
when:
	true
script:
	def chromStart = (row.start as int)
	def chromEnd = (row.end as int)
	def len = 1 + chromEnd - chromStart
	def xStart = java.lang.Math.max(1,chromStart - len)
	def xEnd = java.lang.Math.max(1,chromEnd+len) 
"""
hostname 1>&2
set -o pipefail

mkdir -p TMP

cat << EOF > TMP/sn_bigwig.tsv
${L.join("\n")}
EOF

i=1
cut -f 3 TMP/sn_bigwig.tsv | while read BIGWIG
do
	bigWigToBedGraph -chrom="${row.chrom}" -start=${xStart} -end=${xEnd}  "\${BIGWIG}" stdout |\\
		awk -F '\t' '{X1=int(\$2);X2=int(\$3);for(i=X1;i<X2;++i) {printf("%d\t%s\\n",i+1,\$4);}}' > TMP/depth.\${i}.txt

	i=\$((i+1))
done

${LOAD_DIFFBIND()}

cat "${moduleDir}/plot.coverage.R" |\\
	sed 's%__SAMPLESHEET__%TMP/sn_bigwig.tsv%' |\\
	sed 's/__CHROM__/${row.chrom}/g' |\\
	sed 's/__START__/${chromStart}/' |\\
	sed 's/__END__/${chromEnd}/' |\\
	sed 's/__XSTART__/${xStart}/' |\\
	sed 's/__XEND__/${xEnd}/' > TMP/jeter.R

R --vanilla < TMP/jeter.R

mv -v TMP/jeter.pdf "${row.chrom}_${row.start}_${row.end}.pdf"
"""
}


/** merge PDFs using ghostscript */
process MERGE_PDFS {
tag "N=${L.size()}"
afterScript "rm -rf TMP"
input:
	val(L) /* name, list to pdf */
output:
	path("${params.prefix?:""}coverage.pdf"),emit:output
script:
"""
hostname 1>&2
module load gs
mkdir -p TMP

cat << EOF  | awk -F '/' '{printf("%s,%s\\n",\$NF,\$0);}' | LC_ALL=C sort -t, -k1,1V -T TMP | cut -d, -f2  > TMP/jeter.list
${L.join("\n")}
EOF

gs -dBATCH -dNOPAUSE -q -sDEVICE=pdfwrite -dPDFSETTINGS=/prepress -sOutputFile=TMP/jeter.pdf @TMP/jeter.list

mv TMP/jeter.pdf "${params.prefix?:""}coverage.pdf"
"""
}



process README {
executor "local"
input:
	path(samplesheet)
	path(occupancy)
	path(affinity)
	path(pca)
	path(ma)
	path(boxplot)
	path(report)
	path(coverage)
output:
	path("${params.prefix}archive.zip"),emit:zip
	path("index.html"),emit:output
script:
	def hg="hg38"
	def nrows=500
"""
cat << __EOF__ > index.html
<html>
<head>
	<title>${params.prefix}</title>
</head>
<body>
<h1>Diffbind output</h1>
<p><a href="https://bioconductor.org/packages/release/bioc/html/DiffBind.html">DiffBind<a>  Compute differentially bound sites
from multiple ChIP-seq experiments using affinity (quantitative) data. Also enables occupancy (overlap) analysis and plotting functions.</p>

<div><quote>Stark R, Brown G (2011). <i>DiffBind: differential binding analysis of ChIP-Seq peak data.</i>
<a href="http://bioconductor.org/packages/release/bioc/vignettes/DiffBind/inst/doc/DiffBind.pdf">http://bioconductor.org/packages/release/bioc/vignettes/DiffBind/inst/doc/DiffBind.pdf</a>.<br/>
(2012). <i>Differential oestrogen receptor binding is associated with clinical outcome in breast cancer.</i>. 
http://www.nature.com/nature/journal/v481/n7381/full/nature10730.html.<br/>
</quote></div>
<h2>Samplesheet</h2>
<table>
<thead>
	<caption>${params.samplesheet}</caption>
</thead>
<tbody>
__EOF__

awk -F '\t' '{tag=(NR==1?"th":"td"); printf("<tr>"); for(i=1;i<=NF;i++) printf("<%s>%s</%s>",tag,\$i,tag);printf("</tr>\\n"); }' ${samplesheet} >> index.html


cat << __EOF__ >> index.html
</tbody>
</table>

<h2>Downsampling</h2>
<p>BAM files were downsampled to the lowest read count per BAM to avoid error : <b>${params.downsample}</b></p>

<h2>Occupancy analysis</h2>
<p>Peaksets provide insight into the potential occupancy of the ChIPed protein at specific genomic regions.</p>
<div><img src="${occupancy.name}"/></div>

<h2>PCA</h2>
<p>To see how well the samples cluster with one another, we can draw a PCA plot</p>
<div><img src="${pca.name}"/></div>

<h2>Affinity analysis</h2>
<p> binding affinity matrix containing a read count for each sample at every consensus binding site, whether or not it was identified as a peak in that sample</p>
<div><img src="${affinity.name}"/></div>

<h2>MA Plot</h2>
<p>MA plots are a useful way to visualize the relationship between the overall binding level at
each site and the magnitude of the change in binding enrichment between conditions, as well
as the effect of normalization on data.</p>
<div><img src="${ma.name}"/></div>

<h2>Box Plot</h2>
<p>Boxplots provide a way to view how read distributions differ between classes of binding sites.</p>
<div><img src="${boxplot.name}"/></div>

<h2>Coverage</h2>
<p>Coverage in WigFiles</p>
<div><a target="pdf"  href="${coverage.name}">${coverage.name}</a></div>

<h2>${nrows} first filtered results.</h2>
<table>
<thead>
        <caption>${params.samplesheet}</caption>
</thead>
<tbody>
__EOF__

gunzip -c *filtered*.bed.gz | head -n ${nrows+1} | awk -F '\t' '{tag=(NR==1?"th":"td"); printf("<tr>"); if(NR==1) {printf("<th>Position</th>");} else {printf("<td><a target=\\"ucsc\\" href=\\"http://genome.ucsc.edu/cgi-bin/hgTracks?db=${hg}&amp;position=%s%%3A%s-%s\\">%s:%s-%s</a></td>",\$1,\$2,\$3,\$1,\$2,\$3);}  for(i=4;i<=NF;i++) printf("<%s>%s</%s>",tag,\$i,tag);printf("</tr>\\n"); }'  >> index.html


cat << __EOF__ >> index.html
</tbody>
</table>
</body>
</html>
__EOF__


mkdir -p "${params.prefix}archive"

cp -v  index.html '${occupancy}' '${affinity}' '${pca}' '${samplesheet}' *.bed.gz *.bed.gz.tbi ${ma} ${boxplot} ${coverage} ${params.prefix}archive/

zip -9r "${params.prefix}archive.zip" "${params.prefix}archive"
"""
}
