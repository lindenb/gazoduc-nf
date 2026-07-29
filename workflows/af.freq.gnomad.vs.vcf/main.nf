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
nextflow.enable.dsl=2

include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { jvarkitJar                               } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { GTF_TO_BED                               } from '../../modules/jvarkit/gtf2bed'
include { VCF_INPUT                                } from '../../subworkflows/nf/vcf_input'
include { BED_TO_CONTIGS                           } from '../../subworkflows/bed/bed2contigs'
include { VCF_TO_CONTIGS                           } from '../../subworkflows/bcftools/vcf2contigs'
include { GHOSTSCRIPT_MERGE                        } from '../../modules/gs/merge'
include { CAT as CAT_DIFF                          } from '../../modules/utils/cat'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref'
include { COMPILE_VERSIONS                         } from '../../modules/versions/main.nf'
include { MULTIQC                                  } from '../../modules/multiqc'

workflow {
	versions = channel.empty()
	multiqc = channel.empty()	

	if(isBlank(params.fasta)) {
		exit(-1,"--fasta missing");
		}
	if(isBlank(params.samplesheet)) {
		exit(-1,"--samplesheet missing");
		}
	if(params.genes!=null && isBlank(params.gtf)) {
		exit(-1,"--gtf missing");
		}
	
	def metadata =[id:"freqgnomad"]

	PREPARE_ONE_REFERENCE(
		metadata.plus([skip_scatter:true]),
		channel.fromPath(params.fasta)
			.map{f->[[id:f.baseName],f]}
		)
    versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

   
	genes_ch = channel.empty()

	if(params.genes!=null) {
		if(isBlank(params.gtf)) {
			exit(-1,"--gtf missing");
			}

		gtf_ch = channel.fromPath("${params.genes}")
				.splitText()
				.map{t->t.trim()}
				.filter{t->!isBlank(t) || t.startsWith("#")}
				.combine(channel.of([[id:"gtf"],file("${params.gtf}")]))
				.map{name,meta,gtf->[meta.plus([id:"${name}",gene_name:"${name}",title:"${name}"]),gtf]}
		
		GTF_TO_BED(
			PREPARE_ONE_REFERENCE.out.dict,
			gtf_ch
			)
		versions  = versions.mix(GTF_TO_BED.out.versions)

		genes_ch = genes_ch.mix(GTF_TO_BED.out.bed)
		}
	
	if(params.bed!=null ) {
		if(params.bed.endsWith(".list")) {
			bed_ch = channel.fromPath("${params.bed}")
				.splitText()
				.map{t->t.trim()}
				.filter{t->!t.isEmpty() || t.startsWith("#")}
				.map{f->file(f)}
				.map{f->[[id:"${f.simpleName}"],f]}
			}
		else
			{
			bed_ch = channel.fromPath("${params.bed}")
				.map{f->[[id:"${f.simpleName}"],f]}
			}
		bed_ch = bed_ch.map{meta,bed->[meta.plus([gene_name:"${meta.id}",title:"${meta.id}"]),bed]}

		genes_ch = genes_ch.mix(bed_ch)
		}
	


	BED_TO_CONTIGS(
		metadata.plus([first_line:(params.bed==null)]),
		genes_ch
		)
	versions  = versions.mix(BED_TO_CONTIGS.out.versions)
	
        VCF_INPUT(
		metadata.plus([
			path: params.samplesheet,
			arg_name: "samplesheet",
			require_index : true,
			required: true,
			unique : false
			]))
	versions = versions.mix(VCF_INPUT.out.versions)

	
	gnomad_ch = [[id:"gnomad"],file("${params.gnomad}"),file("${params.gnomad}.tbi")]

	VCF_TO_CONTIGS(
		metadata,
		VCF_INPUT.out.vcf
		)
	versions = versions.mix(VCF_TO_CONTIGS.out.versions)

	/** group bed and vcf per contig */
	dispatch1 = BED_TO_CONTIGS.out.bed
		.combine(VCF_TO_CONTIGS.out.vcf)
		.filter{meta1,_bed,meta2,_vcf,_tbi->meta1.contig==meta2.contig}
		.map{meta1,bed,_meta2,vcf,tbi->[meta1,bed,[vcf,tbi]]}
		.groupTuple()
		.map{meta,beds,vcffiles->[meta,beds[0],vcffiles.flatten().sort()]}
		.multiMap{meta,bed,vcffiles->
			bed: [meta,bed]
			vcf: [meta,vcffiles]
		}

	
	PLOT_INTERVAL(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		gnomad_ch,
		[ [id:"sample2pop"],(params.sample2pop==null?([]):file("${params.sample2pop}"))],
		dispatch1.vcf,
		dispatch1.bed
		)
	versions = versions.mix(PLOT_INTERVAL.out.versions)
	multiqc = multiqc.mix(PLOT_INTERVAL.out.png)

	CAT_DIFF(
		PLOT_INTERVAL.out.diff
			.map{_m,f->f}
			.collect()
			.map{f->[[id:metadata.id],f.sort()]}
		)

	
	GHOSTSCRIPT_MERGE(
		PLOT_INTERVAL.out.pdf
			.map{_m,f->f}
			.collect()
			.map{f->[[id:metadata.id],f.sort()]}
		)

	versions = versions.mix(GHOSTSCRIPT_MERGE.out.versions)

	if(parseBoolean(params.with_multiqc)) {
		COMPILE_VERSIONS(versions.collect())
		
		MULTIQC(
			[[id:"noconfig"],[]] ,
			multiqc
				.map{_meta,f->f}
				.mix(COMPILE_VERSIONS.out.multiqc)
				.collect()
				.map{files->[metadata,files.sort()]}
			)
		}
	runOnComplete(workflow)
	}

process PLOT_INTERVAL {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
conda "${moduleDir}/../../conda/bioinfo.01.yml"

input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(gnomad),path(gnomad_tbi)
	tuple val(meta4),path(sample2pop)
	tuple val(meta5),path(vcfs)
	tuple val(meta ),path(bed)
output:
	tuple val(meta),path("*.differences.txt"),optional:true,emit:diff
	tuple val(meta),path("*.pdf"),optional:true,emit:pdf
	tuple val(meta),path("*.png"),optional:true,emit:png
	path("versions.yml"),emit:versions
script:
	def vcfs_only =  vcfs.findAll{t->t.name.endsWith(".vcf.gz") || t.name.endsWith(".bcf")}
	def af_tag = task.ext.af_tag?:"AF_nfe"
	def jvm = task.ext.jvm?:""
	def max_diff = task.ext.max_diff?:0.1	
	def args1  = task.ext.args1?:""
	def args2  = task.ext.args2?:""
	def pdf = true
	def image_size = ((task.ext.image_size?:500)/(pdf?72.0:1) as int)
	def prefix = task.ext.prefix?:"${meta.id}"
	def max_af = task.ext.max_af?:-1
	def left_align = (task.ext.left_align as boolean)
"""
mkdir -p TMP
set -x

# merge exon bed

cut -f1,2,3 "${bed}"|\\
 	sort -T TMP -S ${task.memory.kilo} -t '\t' -k1,1 -k2,2n |\\
	bedtools merge > TMP/intervals.bed


# sample in vcf
bcftools query -l "${vcfs_only[0]}" |\\
	sort -T TMP |\\
	uniq > TMP/samples.txt

if ${sample2pop?true:false}
then
	sort -t '\t' -k1,1 "${sample2pop}" |\\
			join -t '\t' -o '1.1,2.2' -1 1 -2 1 TMP/samples.txt - > TMP/sample2pop.tsv
	
	cut -f1 TMP/sample2pop.tsv >  TMP/samples.txt

else
	sed 's/\$/\tuser/'  TMP/samples.txt >  TMP/sample2pop.tsv
fi



# convert the bed for the user vcf
java ${jvm} -jar ${jvarkitJar()} bedrenamechr \\
	-f ${vcfs_only[0]} \\
	--column 1 \\
	--convert SKIP \\
	TMP/intervals.bed > TMP/user.bed

# convert the bed for the gnomad
java ${jvm} -jar ${jvarkitJar()} bedrenamechr \\
	-f "${gnomad}" \\
	--column 1 \\
	--convert SKIP \\
	TMP/intervals.bed > TMP/gnomad.bed


## extract variants for gnomad
bcftools view -O u  ${args2} \
	--regions-file TMP/gnomad.bed \\
	"${gnomad}" |\\
	${left_align?"bcftools norm --fasta-ref \"${fasta}\" -O u |":""} \\
	bcftools query -f '%CHROM\t%POS\t%REF\t%ALT,%INFO/${af_tag}\\n' |\\
	sort -T TMP -S ${task.memory.kilo} -t ',' -k1,1 > TMP/gnomad.af.csv

head TMP/gnomad.af.csv 1>&2

cut -f2 TMP/sample2pop.tsv  | uniq | sort -T TMP | uniq | while read POP
do

	# label for outliers
	echo "gnomad\tuser_vcf\tlabel\tpopulation" > TMP/labels.tsv

	# subset samples for this population
	awk -v P=\"\${POP}" -F '\t' '(\$2==P) {print \$1;}' TMP/sample2pop.tsv |\\
		sort -T TMP | uniq > TMP/pop.samples.txt 
	
	if ! [ -s TMP/pop.samples.txt ] ; then
		continue
	fi

	# extract samples
	bcftools concat --regions-file TMP/user.bed  -a ${vcfs_only.join(" ")} -O u |\\
		bcftools view --samples-file TMP/pop.samples.txt -O u |\\
		bcftools norm --multiallelics -both -O u - |\\
		${left_align?"bcftools norm --fasta-ref \"${fasta}\" -O u |":""} \\
		bcftools +fill-tags -i 'AC>0 && ALT!="*"' -O u -- -t AC,AF |\\
		bcftools view -O u ${args1} |\\
		bcftools query -f '%CHROM\t%POS\t%REF\t%ALT,%INFO/AF\\n' |\
		java ${jvm} -jar ${jvarkitJar()} bedrenamechr \\
			-f ${gnomad} \\
			--column 1 \\
			--convert SKIP |\\
		sort -S ${task.memory.kilo} -T TMP -t ',' -k1,1 |\\
		uniq> TMP/user.af.csv
	
	join -o '1.1,2.1,1.2,2.2' -t ',' -1 1 -2 1 TMP/gnomad.af.csv TMP/user.af.csv > TMP/join.csv

	# unmatched lines output is VAR1,VAR2,AF1,AF2
	join -v 1 -t ',' -1 1 -2 1 TMP/gnomad.af.csv TMP/user.af.csv | awk -F, '{printf("%s,NA,%s,0.0\\n",\$1,\$2);}'  >> TMP/join.csv
	join -v 2 -t ',' -1 1 -2 1 TMP/gnomad.af.csv TMP/user.af.csv | awk -F, '{printf("NA,%s,0.0,%s\\n",\$1,\$2);}'  >> TMP/join.csv
	tail TMP/join.csv 1>&2

	# remove '.' from data, sometimes shit happens
	awk -F, '!(\$3=="." || \$4==".")' TMP/join.csv > TMP/join.csv.bis
	mv -v TMP/join.csv.bis TMP/join.csv

	head TMP/join.csv 1>&2

	# high differences
	awk -vPOP=\${POP} -F, '{
			T=\$1;
			if(T=="NA") T=\$2;
			split(T,a,/[\t]/);
			W=sprintf("%s:%d:%s:%s",a[1],a[2],a[3],a[4]);
			A=\$3*1.0;
			B=\$4*1.0;
			D=A-B;
			if(D<0) D=D*-1;
			if(D>=${max_diff}) {
				printf("%f\t%f\t%s\t%s\\n",\$3,\$4,W,POP);
				}
			}' TMP/join.csv |\\
		sort | uniq >> TMP/labels.tsv
	

	# publish if not empty
	if [ -s "TMP/join.csv" ] ; then

		echo "gnomad,user_vcf" > TMP/\${POP}.join.csv
		cut -d, -f3,4  "TMP/join.csv" >> "TMP/\${POP}.join.csv"

		echo -n "\${POP}\tTMP/\${POP}.join.csv" >> TMP/manifest.txt

		# title for pdf with number of samples
		awk -v P=\${POP} 'END{printf("\t%s (N=%d)\\n",P,NR);}' TMP/pop.samples.txt >> TMP/manifest.txt
	fi

	rm TMP/pop.samples.txt TMP/join.csv
done



cat << '__EOF__' > jeter.R
TT<-read.table("TMP/manifest.txt",header = FALSE,sep="\t",comment.char="",col.names=c("title","path","title2"),stringsAsFactors=FALSE)
head(TT)

labels <-read.table("TMP/labels.tsv",header = TRUE,sep="\t",comment.char="", stringsAsFactors=FALSE,colClasses=c("numeric","numeric","character","character"))
head(labels)

colors <-  rainbow(nrow(TT),alpha=0.6)

maxXY <- 0.0

# get max AF in all files
for(i in c(1:nrow(TT))) {
        T2 <- read.table(TT[i,2],header = TRUE,sep=",",comment.char="",colClasses=c("numeric","numeric"))
        if(nrow(T2)==0) continue;
	maxXY = max(T2[,1])
	maxXY = max(T2[,2])
	}

# extend a little so see max points
maxXY <- maxXY + maxXY*0.01

if(maxXY==0.0 || maxXY > 0.8) {
	maxXY <- 1.001
	}

# max af was specified by user
if(${max_af} > 0) {
	maxXY = ${max_af}
	}

${pdf?"pdf":"png"}("TMP/out.${pdf?"pdf":"png"}" ${pdf?"":",unit=\"px\""} ,width=${image_size},height=${image_size})

for(i in c(1:nrow(TT))) {
	T2<-read.table(TT[i,2],header = TRUE,sep=",",comment.char="",colClasses=c("numeric","numeric"))
	if(nrow(T2)==0) continue;
	if(i==1) {
		plot(x=T2\$gnomad,
			y=T2\$user_vcf,
			type = "p",
			main="${meta.id}",
			sub ="INFO/${af_tag}",
			xlab="AF ${gnomad}",
			ylab="AF ${vcfs_only[0].name}",
			las=2,
			xlim=c(0,maxXY),
			ylim=c(0,maxXY),
			col= colors[i],
			pch=16
			)
		# diagonal
		segments(0.,0,1.0,1.0,col="gray",lty="dotted")

		# plot vertical and horizontal delim for rares frequencies
		rareAF <- 0.01
		abline(v = rareAF, col="gray",lty="dotted")
		abline(h = rareAF, col="gray",lty="dotted")

		# labels
		if(nrow(labels)>0) {
			text(x=labels\$gnomad,y=labels\$user_vcf,labels\$label, cex=0.4)
			}
	} else {
		par(new = TRUE)
		plot(x=T2\$gnomad,
			y=T2\$user_vcf,
			type = "p",
			axes=FALSE,
			ann=FALSE,
			col= colors[i],
			xlim=c(0,maxXY),
			ylim=c(0,maxXY),
			pch=16
			)
		
	}

}

legend("bottomright",legend=TT[,3],title="population",pch=16,col=colors) 
dev.off()
__EOF__


if test -s TMP/manifest.txt
then
	head TMP/manifest.txt 1>&2
	R --vanilla --quiet < jeter.R
fi


mv -v "TMP/out.${pdf?"pdf":"png"}" "${prefix}_mqc.${pdf?"pdf":"png"}"

awk '{printf("${meta.id}\t%s\\n",\$0);}'

awk '(NR==1){printf("#%s\tgene\\n",\$0);next;} {printf("%s\t${meta.id}\\n",\$0);}' TMP/labels.tsv | sort | uniq > "TMP/diff.txt"

if test -s TMP/diff.txt
then
	mv -v TMP/diff.txt	"${prefix}.differences.txt"
fi

# extract highest AF, sort
awk -F '\t' '(NR>1) {M=(\$1*1.0 - \$2*1.0);if(M<0) {M=-M;}  printf("%f\t%s\\n",M,\$0);}' TMP/labels.tsv | sort -T TMP -t '\t' -k1,1gr | cut -f2- | head -n 10  > TMP/jeter1.txt


if test -s TMP/jeter1.txt ; then
	echo "todo"
fi


cat << EOF > versions.yml
${task.name}:
	R : todo
	jvarkit : todo
	bcftools: todo
EOF


"""
stub:
"""
touch versions.yml
"""
}	
