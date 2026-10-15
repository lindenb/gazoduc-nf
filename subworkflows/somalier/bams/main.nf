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

include { SOMALIER_DOWNLOAD_SITES } from '../../../modules/somalier/download.sites'
include { EXTRACT_BAM             } from '../../../modules/somalier/extract'
include { RELATE                  } from '../../../modules/somalier/relate'
include { AB_PLOT                 } from '../../../modules/somalier/ab_plot'
include { parseBoolean            } from '../../../modules/utils/functions.nf'

workflow SOMALIER_BAMS {
	take:
		metadata
		fasta
		fai
		dict
		bams_ch // sample,bam,bai or meta,bam,bai,fasta,fai,dict
		pedigree // pedigree for somalier
		sites_vcf_ch //file or channel.empty()   [meta,vcf,vcf_idx]
	main:
		version_ch = channel.empty()
		
		bams_ch
				.count()
				.filter{c->c<=1}
				.view{"I won't run Somalier because there is just one or zero BAMs."}


		/** need at least two BAM */
		fasta2 = bams_ch
				.count()
				.filter{c->c > 1}
				.combine(fasta)
				.map{_count,meta,fa->[meta,fa]}

		/* sites PROVIDED */
		sites_vcf_ch =  bams_ch
			.count()
			.filter{c->c>1} /* at least 2 bams */
			.combine(sites_vcf_ch)
			.map{_count,meta,vcf,idx->[meta,vcf,idx]}


		fasta3 = sites_vcf_ch
			.ifEmpty("GUARD")
			.filter{v->v=="GUARD"}
			.combine(fasta2)
			.map{_guard,meta,fa->[meta,fa]}


		SOMALIER_DOWNLOAD_SITES(fasta3,fai,dict)
		version_ch = version_ch.mix(SOMALIER_DOWNLOAD_SITES.out.versions)
		sites_vcf_ch= sites_vcf_ch.mix(SOMALIER_DOWNLOAD_SITES.out.vcf)


		/** check only one VCF site */
		sites_vcf_ch
			.count()
			.filter{c->c!=1}
			.subscribe{c->exit(-1,"SOMALIER_BAMS:expected 1 user site but got ${c}.")}

		sites_vcf_ch = sites_vcf_ch
			.toSortedList()
			.map{array->array[0]}


		ch1 = bams_ch.branch {row->
				tuple6: row.size()==6 /* meta,bam,bai,fasta,fai,dict */
				tuple3: row.size()==3 /* meta,bam,bai */
				other:true
				}


		ch1.other.subscribe{row->exit(-1,"bad input for somalier ${row} size=${row.size()}");}
	


		ch2 = ch1.tuple3
			.combine(fasta2)
			.combine(fai)
			.map{meta1,bam,bai,_meta2,fa,_meta3,faidx-> [meta1,bam,bai,fa,faidx] }
			.mix( ch1.tuple6.map{meta1,bam,bai,fa,faidx,_dict-> [meta1,bam,bai,fa,faidx] })


		/**
		 *
		 * EXTRACT BAM
		 *
		 */
		EXTRACT_BAM(sites_vcf_ch, ch2)
		version_ch = version_ch.mix(EXTRACT_BAM.out.versions.toSortedList().map{array->array[0]})
	

		all_extract_ch = EXTRACT_BAM.out.output
			.map{_meta,xtract->xtract}
			.collect()
			.map{files->[[id:"${metadata.id?:"somalier"}"],files.sort()]}

		/**
		 *
		 * RELATE
		 *
		 */
		RELATE(
			fasta2,
			fai,
			dict,
			all_extract_ch,
			pedigree
			)
		version_ch = version_ch.mix(RELATE.out.versions)

		/**
		 *
		 * MATRIX
		 *
		 */
		if(metadata.with_plot_matrix==null || parseBoolean(metadata.with_plot_matrix)) {
			PLOT_MATRIX(RELATE.out.output
				.map{r->[r[0],r[1].find{v->v.name.endsWith(".pairs.tsv")}]})
			version_ch = version_ch.mix(PLOT_MATRIX.out.versions)
			}

		/**
		 *
		 *  AB_PLOT
		 *
		 */
		if(metadata.with_ab_plot==null || parseBoolean(metadata.with_ab_plot)) {
			AB_PLOT(
				sites_vcf_ch,
				all_extract_ch
				)
			version_ch = version_ch.mix(AB_PLOT.out.versions)
			ab_plot = AB_PLOT.out.html
			}
		else
			{
			ab_plot = channel.empty()
			}
	emit:
		output = RELATE.out.output
		versions = version_ch
		zip = RELATE.out.zip
		multiqc = RELATE.out.multiqc
		ab_plot 
}




process PLOT_MATRIX {
label "process_quick"
afterScript "rm -rf TMP"
conda  "${moduleDir}/../../../conda/bioinfo.01.yml"
tag "${meta.id}"
input:
	tuple val(meta),path(pairs)
output:
	tuple val(meta),path("*.pdf"),emit:pdf
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}"
	def title = task.ext.title?:"Relatedness Heatmap"
"""
mkdir -p TMP

cut -f1,2,3 "${pairs}" | sed 's/^#//' |\
	awk -F '\t' '(\$3!="-nan" && \$3!="-inf")'  > TMP/jeter.tsv 

cat << '__EOF__' | R --no-save 1>&2

# Read the data, treating '-nan' as NA
df <- read.table("TMP/jeter.tsv", header=TRUE, sep="\t", na.strings=c("-nan","-inf"))

head(df)

# Create a matrix with sample_b as rows and sample_a as columns
mat <- with(df, tapply(relatedness, list(sample_b, sample_a), function(x) {
  if(length(x)==0) return(NA)
  # If there are repeated pairs, take the mean; adjust as needed
  mean(x, na.rm=TRUE)
}))

summary(mat)

# Set up color palette (blue for low, white for mid, red for high, grey for NA)
my_colors <- colorRampPalette(c("blue", "white", "red"))(100)

#min_rel <-  min(mat, na.rm=TRUE)
min_rel <- 0.0
#max(1.0,max(mat, na.rm=TRUE)
max_rel <-  1;0


print(min_rel)
print(max_rel)

# Open a PDF device
pdf("${prefix}.pdf", width=20, height=20)

# Plot the heatmap
image(
  1:ncol(mat), 1:nrow(mat), t(mat), 
  col=my_colors,
  axes=FALSE,
  xlab="Sample A",
  ylab="Sample B",
  zlim=c(min_rel, max_rel),
  main="${title}"
)
# Add NA as grey
#na_points <- which(is.na(t(mat)), arr.ind=TRUE)
#if(length(na_points) > 0) {
#  points(na_points[,1], na_points[,2], pch=15, col="grey80", cex=1.5)
#}
# Add axis labels
axis(1, at=1:ncol(mat), labels=colnames(mat), las=2, cex.axis=0.8)
axis(2, at=1:nrow(mat), labels=rownames(mat), las=2, cex.axis=0.8)
box()

dev.off()
__EOF__

touch versions.yml
"""
stub:
"""
touch versions.yml ${meta.id}.pdf
"""
}
