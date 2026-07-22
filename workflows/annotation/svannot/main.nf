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


include { validateParameters                          } from 'plugin/nf-schema'
include { paramsHelp                                  } from 'plugin/nf-schema'
include { paramsSummaryLog                            } from 'plugin/nf-schema'
include { samplesheetToList                           } from 'plugin/nf-schema'
include { runOnComplete                               } from '../../../modules/utils/functions.nf'
include { parseBoolean                                } from '../../../modules/utils/functions.nf'
include { PREPARE_ONE_REFERENCE                       } from '../../../subworkflows/samtools/prepare.one.ref'
include { VCF_INPUT                                   } from '../../../subworkflows/nf/vcf_input'
include { DOWNLOAD_GTF_OR_GFF3  as  DOWNLOAD_GTF      } from '../../../modules/gtf/download'
include { GTF_TO_BED                                  } from '../../../modules/jvarkit/gtf2bed'
include { JVARKIT_VCFGNOMADSV                         } from '../../../modules/jvarkit/vcfgnomadsv'
include { BEDTOOLS_SLOP                               } from '../../../modules/bedtools/slop'
include { BEDTOOLS_MERGE                              } from '../../../modules/bedtools/merge'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_SELECT_LEN   } from '../../../modules/bcftools/view'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_INV          } from '../../../modules/bcftools/view'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_INDEL        } from '../../../modules/bcftools/view'
include { BCFTOOLS_VIEW as BCFTOOLS_VIEW_INS          } from '../../../modules/bcftools/view'
include { ANNOTSV                                     } from '../../../subworkflows/annotsv'
include { DGV_DOWNLOAD                                } from '../../../modules/dgv/download'
include { READ_SAMPLESHEET                            } from '../../../subworkflows/nf/read_samplesheet'
include { META_TO_BAMS                                } from '../../../subworkflows/samtools/meta2bams1'
include { BCFTOOLS_QUERY as BCFTOOLS_QUERY_INV        } from '../../../modules/bcftools/query'
include { BCFTOOLS_QUERY as BCFTOOLS_QUERY_INDEL      } from '../../../modules/bcftools/query'
include { BCFTOOLS_INDEX as   BCFTOOLS_INDEX0         } from '../../../modules/bcftools/index'
include { BCFTOOLS_INDEX as   BCFTOOLS_INDEX1         } from '../../../modules/bcftools/index'
include { COVERAGE_GRID                               } from '../../../modules/jvarkit/coveragegrid'
include { JVARKIT_SVLEN                               } from '../../../modules/jvarkit/svlen'
include { VCF_BED as JVARKIT_VCFBED_DGV               } from '../../../modules/jvarkit/vcfbed'
include { GHOSTSCRIPT_MERGE                           } from '../../../modules/gs/merge/main.nf'
include { PDF_NAVIGATION as PDF_NAVIGATION_INV        } from '../../../modules/pdf/navigation/main.nf'
include { GTF_ANNOTATION                              } from '../../../modules/gtf/annot1/main.nf'
include { PLOT_COVERAGE_01                            } from '../../../subworkflows/plotdepth'
include { VCF_FOR_IGV                                 } from '../../../modules/jvarkit/vcf4igv'
include { DOSAGE_SENSIVITY_DOWNLOAD                   } from '../../../modules/clinicalgenome/download'
include { BCFTOOLS_ANNOTATE_TABIX as DOSAGE_ANNOT_HI  } from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as DOSAGE_ANNOT_TI  } from '../../../modules/bcftools/annotate.tabix'
include { BCFTOOLS_ANNOTATE_TABIX as ANNOT_GTEX       } from '../../../modules/bcftools/annotate.tabix'
include { GTEX_GENE_MEDIAN                            } from '../../../modules/gtex/gene_median'
include { ECHO as ECHO_GTEX_COLUMNS                   } from '../../../modules/utils/echo'
include { ECHO as ECHO_GTEX_HEADERS                   } from '../../../modules/utils/echo'
include { VCF_BIOALCIDAEJDK                           } from '../../../modules/jvarkit/vcf.bioalcidaejdk'
include { GTF_RETROCOPY                               } from '../../../modules/jvarkit/gtfretrocopy'


workflow {
		validateParameters()

		if( params.help ) {
			log.info(paramsHelp())
			exit(0);
		}  else {
		// Print summary of supplied parameters
		log.info(paramsSummaryLog(workflow));
		}

	if(params.fasta==null) {
		exit(-1,"undefined --fasta");
		}
	if(params.samplesheet==null) {
		exit(-1,"undefined --samplesheet");
		}
	multiqc = channel.empty()
	versions = channel.empty()
	def metadata = [id:"annotsv"]
		

	PREPARE_ONE_REFERENCE(
		metadata,
		channel.fromPath(params.fasta).map{f->[[id:f.baseName],f]}
		)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)
	

	READ_SAMPLESHEET(
        [arg_name:"samplesheet"],
        params.samplesheet
        )
	versions = versions.mix(READ_SAMPLESHEET.out.versions)

	META_TO_BAMS(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		READ_SAMPLESHEET.out.samplesheet
		)
	versions = versions.mix(META_TO_BAMS.out.versions)

	DOWNLOAD_GTF(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(DOWNLOAD_GTF.out.versions)


    DGV_DOWNLOAD( PREPARE_ONE_REFERENCE.out.dict )
    versions = versions.mix(DGV_DOWNLOAD.out.versions)


	VCF_INPUT(
        metadata.plus([
			path:params.vcf,
			require_index:true,
			arg_name:"vcf",
			required: true,
			unique : false
			])
        )
    versions = versions.mix(VCF_INPUT.out.versions)

	if(params.bed==null) {
		bed = PREPARE_ONE_REFERENCE.out.scatter_bed
	} else if(params.bed.matches("(coding[_-])?(exon|gene)s?")) {
		GTF_TO_BED(
			PREPARE_ONE_REFERENCE.out.dict,
			DOWNLOAD_GTF.out.gtf.map{meta,gtf,_tbi->[meta,gtf]}
			)
		versions = versions.mix(GTF_TO_BED.out.versions)
		bed =  GTF_TO_BED.out.bed
	} else {
		bed =channel.of(params.bed).map{f->[[id:"bed"],file(f)]}
	}

	BEDTOOLS_SLOP(
		PREPARE_ONE_REFERENCE.out.fai,
		bed
		)
	versions = versions.mix(BEDTOOLS_SLOP.out.versions)

	BEDTOOLS_MERGE( BEDTOOLS_SLOP.out.bed )
	versions = versions.mix(BEDTOOLS_MERGE.out.versions)

	/** add SVLEN attribute if it is missing */
	JVARKIT_SVLEN(
		VCF_INPUT.out.vcf.map{meta,f,_tbi->[meta,f]}
		)
	versions = versions.mix(JVARKIT_SVLEN.out.versions)
	vcf = JVARKIT_SVLEN.out.vcf

	BCFTOOLS_INDEX0(vcf)
	versions = versions.mix(BCFTOOLS_INDEX0.out.versions)
	vcf = BCFTOOLS_INDEX0.out.vcf

	/** remove small, large indels , non-PASS */
	BCFTOOLS_VIEW_SELECT_LEN(
		BEDTOOLS_MERGE.out.bed,
		[[id:"no_sample"],[]],
		vcf
		)
	versions = versions.mix(BCFTOOLS_VIEW_SELECT_LEN.out.versions)
	vcf = BCFTOOLS_VIEW_SELECT_LEN.out.vcf

	
	/** annotate with DGV */
	if(parseBoolean(params.with_dgv)) {
		JVARKIT_VCFBED_DGV(
			DGV_DOWNLOAD.out.bed,
			vcf
			)
		versions = versions.mix(JVARKIT_VCFBED_DGV.out.versions)
		vcf = JVARKIT_VCFBED_DGV.out.vcf
		}
	
	/** filter out frequent in gnomad */
	if(parseBoolean(params.with_gnomad) && params.gnomad_sv!=null) {
		
		JVARKIT_VCFGNOMADSV(
			[[id:"gnomadsv"],file("${params.gnomad_sv}"),file("${params.gnomad_sv}.tbi")],
			vcf
			)
		versions = versions.mix(JVARKIT_VCFGNOMADSV.out.versions)
		vcf = JVARKIT_VCFGNOMADSV.out.vcf
		}

	/** DOSAGE SENSIBILITY */
	if(parseBoolean(params.with_dosage_sensibility)) {
		DOSAGE_SENSIVITY_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
		versions = versions.mix(DOSAGE_SENSIVITY_DOWNLOAD.out.versions)
		
		DOSAGE_ANNOT_HI(
			DOSAGE_SENSIVITY_DOWNLOAD.out.hi_tabix,
			DOSAGE_SENSIVITY_DOWNLOAD.out.hi_headers,
			DOSAGE_SENSIVITY_DOWNLOAD.out.hi_columns,
			vcf
			)
		versions = versions.mix(DOSAGE_ANNOT_HI.out.versions)
		vcf = DOSAGE_ANNOT_HI.out.vcf

		DOSAGE_ANNOT_TI(
			DOSAGE_SENSIVITY_DOWNLOAD.out.ti_tabix,
			DOSAGE_SENSIVITY_DOWNLOAD.out.ti_headers,
			DOSAGE_SENSIVITY_DOWNLOAD.out.ti_columns,
			vcf
			)
		versions = versions.mix(DOSAGE_ANNOT_TI.out.versions)
		vcf = DOSAGE_ANNOT_TI.out.vcf
		}
	
	/** GTEX */
	if(parseBoolean(params.with_gtex_median)) {
		GTEX_GENE_MEDIAN(
			DOWNLOAD_GTF.out.gtf.map{meta,gtf,_tbi->[meta,gtf]}
			)
		versions = versions.mix(GTEX_GENE_MEDIAN.out.versions)

		

		ECHO_GTEX_COLUMNS([id:"ihc_cols",here_document:true,message:"CHROM\nPOS\nEND\nGTEX_MEDIAN unique"])
		ECHO_GTEX_HEADERS([id:"ihc_headers",here_document:true,message: "##INFO=<ID=GTEX_MEDIAN,Number=.,Type=String,Description=\"GTEX Median gene-level TPM by tissue. Median expression  jvarkit.info.bean=(gene_id|gene_name|tissue|tpm) \">"]
				)

		ANNOT_GTEX(
			GTEX_GENE_MEDIAN.out.tabix,
			ECHO_GTEX_HEADERS.out.output,
			ECHO_GTEX_COLUMNS.out.output,
			vcf
			)
		versions = versions.mix(ANNOT_GTEX.out.versions)
		vcf = ANNOT_GTEX.out.vcf
		}
	


	/**
	GTF ANNOTATION
	*/
	if(parseBoolean(params.with_gtf)) {
		GTF_ANNOTATION(
			PREPARE_ONE_REFERENCE.out.fai,
			DOWNLOAD_GTF.out.gtf.map{meta,gtf,_tbi->[meta,gtf]},
			[[id:"no_roi"],[]],
			vcf
			)
		versions = versions.mix(GTF_ANNOTATION.out.versions)
		vcf = GTF_ANNOTATION.out.vcf
		}

	/** index vcf */
	BCFTOOLS_INDEX1(vcf)
	versions = versions.mix(BCFTOOLS_INDEX1.out.versions)
	vcf = BCFTOOLS_INDEX1.out.vcf
	
	/* search retrocopies, before filtering out some variants */
	if(parseBoolean(params.with_retrocopy)) {
		GTF_RETROCOPY(
			DOWNLOAD_GTF.out.gtf.map{meta,gtf,_tbi->[meta,gtf]},
			[[id:"noknown"],[]],
			vcf
			)
		versions = versions.mix(GTF_RETROCOPY.out.versions)
		}

	if(parseBoolean(params.with_annotsv)) {
		ANNOTSV(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			vcf
			)
		versions = versions.mix(ANNOTSV.out.versions)
		}

	/** syntheses INDEL */
	VCF_BIOALCIDAEJDK(
			[[id:"script"],file("${moduleDir}/assets/synthese.code")],
			[[id:"noped"],[]],
			vcf.map{meta,f,_t->[meta,f]}
			)
	versions = versions.mix(VCF_BIOALCIDAEJDK.out.versions)


	BCFTOOLS_VIEW_INDEL(
		[[id:"nobed"],[]],
		[[id:"no_sample"],[]],
		vcf
		)
	versions = versions.mix(BCFTOOLS_VIEW_INDEL.out.versions)

	/** convert indels to BED */
	BCFTOOLS_QUERY_INDEL(BCFTOOLS_VIEW_INDEL.out.vcf)
	versions = versions.mix(BCFTOOLS_QUERY_INDEL.out.versions)

	BCFTOOLS_VIEW_INS(
		[[id:"nobed"],[]],
		[[id:"no_sample"],[]],
		vcf
		)
	versions = versions.mix(BCFTOOLS_VIEW_INS.out.versions)

	/* bam are available */
	if( params.samplesheet.endsWith(".csv") || params.samplesheet.endsWith(".tsv")) {
			VCF_FOR_IGV(
				PREPARE_ONE_REFERENCE.out.fasta,
				PREPARE_ONE_REFERENCE.out.fai,
				PREPARE_ONE_REFERENCE.out.dict,
				[[id:"samplesheet"],file("${params.samplesheet}")],
				vcf.map{meta,f,_t->[meta,f]}
				)
			versions = versions.mix(VCF_FOR_IGV.out.versions)
			}

	


	if(parseBoolean(params.with_plot_coverage)) {
		PLOT_COVERAGE_01(
			metadata,
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			DOWNLOAD_GTF.out.gtf,
			BCFTOOLS_QUERY_INDEL.out.output,
			META_TO_BAMS.out.bams
			)
		versions = versions.mix(PLOT_COVERAGE_01.out.versions)
		multiqc = multiqc.mix(PLOT_COVERAGE_01.out.multiqc)
		}


	BCFTOOLS_VIEW_INV(
		[[id:"nobed"],[]],
		[[id:"no_sample"],[]],
		GTF_ANNOTATION.out.vcf.map{meta,vcf_file->[meta,vcf_file,[]]}
		)
	versions = versions.mix(BCFTOOLS_VIEW_INV.out.versions)



	MAKE_SAMPLESHEET2(
		META_TO_BAMS.out.bams
			.map{meta,bam,_bai->"${meta.id}\tBAMS/${bam.name}\t${meta.status=="case"?"red":"green"}"}
			.collect()
			.map{L->[[id:"bams"],L.sort()]}
	)
	
	BCFTOOLS_QUERY_INV(BCFTOOLS_VIEW_INV.out.vcf)
	versions = versions.mix(BCFTOOLS_QUERY_INV.out.versions)
	


	COVERAGE_GRID(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		DOWNLOAD_GTF.out.gtf,
		vcf,
		MAKE_SAMPLESHEET2.out.samplesheet,
		META_TO_BAMS.out.bams
			.map{_meta,bam,bai->[bam,bai]}
			.flatMap()
			.collect()
			.map{L->[[id:"bams"],L.sort()]},
		BCFTOOLS_QUERY_INV.out.output
			.map{_meta,f->f}
			.splitCsv(header:false,sep:'\t')
			.map{row->[[id:"${row[0]}_${row[1]}_${row[2]}",title:"${row[0]}:${row[1]}-${row[2]}"],row[0],(row[1] as int),(row[2] as int)]}
		)
	versions = versions.mix(COVERAGE_GRID.out.versions)

	


	GHOSTSCRIPT_MERGE(COVERAGE_GRID.out.postscript)
	versions = versions.mix(GHOSTSCRIPT_MERGE.out.versions)

	PDF_NAVIGATION_INV(GHOSTSCRIPT_MERGE.out.pdf.map{_m,pdf->pdf}.collect().map{L->[[id:"inversions"],L.sort()]})
	versions = versions.mix(PDF_NAVIGATION_INV.out.versions)

	README()
}



process README {
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
output:
	path("*.md"),emit:readme
script:
"""
touch README.md

cat << 'EOF' >> README.md

input was : ${params.input}

limit to BED: ${params.bed}

SV with a SVLEN   between  `${params.min_svlen} < SVLEN < ${params.max_svlen}` were kept. The othere were discarded.
annotation with DGV: ${params.with_dgv}.

annotation with Gnomad SV: ${params.with_gnomad}.

  - local gnomad sv : `${params.gnomad_sv}`
  - max frequency in gnomad : `${params.max_af}`

annotation with GTF: ${params.with_gtf}
  - filtration after GTF annotation: `${params.gtf_annot_filter}`

scan for retrocopies (experimental) : ${params.with_retrocopy}

EOF


"""
}


process MAKE_SAMPLESHEET2 {
	executor "local"
	input:
		tuple val(meta),val(L)
	output:
		tuple val(meta),path("samplesheet.tsv"),emit:samplesheet
	script:
"""
cat << EOF > samplesheet.tsv
sample\tbam\tcolor
${L.join("\n")}
EOF
"""
}




process APPEND_GENE_NAME {
label "process_single"
conda "${moduleDir}/../../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1),path(fai)
	tuple val(meta2),path(gtf)
	tuple val(meta),path(vcf)
output:
	tuple val(meta),path("*.vcf.gz"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}"
	def slop = task.ext.slop?:1000
"""
mkdir -p TMP

cut -f1,2 "${fai}" | sort -T TMP -t '\t' -k1,1 -k2,2n  > TMP/genome.txt

bcftools query -f '[%CHROM\t%POS0\t%END\t%SVTYPE\t%SVLEN\t%FILTER\t%SAMPLE\t%GT\\n]' '${vcf}' |\\
	awk -F '\t' '(\$8 ~ /[1-9]/)' |\\
	cut -f1-7 |\\
	sort -T TMP -t '\t' -k1,1 -k2,2n > TMP/jeter1.bed

gunzip -c "${gtf}" |\\
awk -F '\t' '(\$3=="gene")'  | \\
jvarkit gtf2bed -c 'gene_name,gene_id' |\\
sort -T TMP -t '\t' -k1,1 -k2,2n > TMP/genes.bed

bedtools slop -g TMP/genome.txt -i TMP/genes.bed -b ${slop} |\\
awk -F '\t' '{OFS="\t";if(\$4!=".") \$4=sprintf("%s_extend${slop}",\$4); if(\$5!=".") \$5=sprintf("%s_extend${slop}",\$5); print;}' |\\
sort -T TMP -t '\t' -k1,1 -k2,2n > TMP/genes_x.bed

bedtools intersect -a TMP/jeter1.bed -b TMP/genes.bed -loj > TMP/jeter.bed

awk -F '\t' '(\$8!=".")' TMP/jeter.bed > TMP/jeter2.bed
awk -F '\t' '(\$8==".")' TMP/jeter.bed |\\
	sort -T TMP -t '\t' -k1,1 -k2,2n |\\
	bedtools intersect -a - -b TMP/genes_x.bed -loj > TMP/jeter3.bed


cat TMP/jeter2.bed TMP/jeter3.bed |\\
	sort -T TMP -t '\t' -k1,1 -k2,2 -k3,3 -k4,4 -k5,5 -k6,6 |\\
	datamash -g 1,2,3,4,5,6 unique 7 countunique 7 unique 11 unique 12|\\
	sort -T TMP -t '\t' -k1,1 -k2,2n > TMP/jeter.bed

mv TMP/jeter.bed "${prefix}.synthese.bed"

touch versions.yml
"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml "${prefix}.synthese.bed"
"""
}
