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

include { validateParameters                       } from 'plugin/nf-schema'
include { paramsHelp                               } from 'plugin/nf-schema'
include { paramsSummaryLog                         } from 'plugin/nf-schema'
include { samplesheetToList                        } from 'plugin/nf-schema'
include {ULTRA_RARES_ITERATION as ITER_10          } from './iteration.part.nf'
include {ULTRA_RARES_ITERATION as ITER_100         } from './iteration.part.nf'
include {ULTRA_RARES_ITERATION as ITER_250         } from './iteration.part.nf'
include {ULTRA_RARES_ITERATION as ITER_500         } from './iteration.part.nf'
include {ULTRA_RARES_ITERATION as ITER_1000        } from './iteration.part.nf'
include {ULTRA_RARES_ITERATION as ITER_ALL         } from './iteration.part.nf'
/*include {ULTRA_RARES_ITERATION as ITER_SECOND      } from './iteration.part.nf'
include {ULTRA_RARES_ITERATION as ITER_THIRD       } from './iteration.part.nf'*/
include { runOnComplete;dumpParams                 } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { SAMTOOLS_STATS                           } from '../../modules/samtools/stats'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions/main.nf'
include { PREPARE_ONE_REFERENCE                    } from '../../subworkflows/samtools/prepare.one.ref2'
include { META_TO_BAMS                             } from '../../subworkflows/samtools/meta2bams2'
include { READ_SAMPLESHEET                         } from '../../subworkflows/nf/read_samplesheet'
include { GTF_INPUT                                } from '../../subworkflows/nf/gtf_input'
include { GTF_TO_EXOME                             } from '../../modules/gtf/gtf2exome1'
include { BEDTOOLS_MAKEWINDOWS                     } from '../../modules/bedtools/makewindows'
include { BED_CLUSTER                              } from '../../modules/jvarkit/bedcluster'
include { SNPEFF_DOWNLOAD                          } from '../../modules/snpeff/download'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_HTML      } from '../../modules/jvarkit/vcf2table'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_TXT       } from '../../modules/jvarkit/vcf2table'
include { JVARKIT_FILTER_LOWQUAL                   } from '../../modules/jvarkit/lowqual'
include { GROUP_BY_GENE                            } from '../../modules/jvarkit/groupbygene'
include { META_TO_PED                              } from '../../subworkflows/pedigree/meta2ped'
include { VCF_INPUT as GNOMAD_INPUT                } from '../../subworkflows/nf/vcf_input'
include { ENCODE_BLACKLIST                         } from '../../modules/encode/blacklist' 
include { BEDTOOLS_SUBTRACT                        } from '../../modules/bedtools/subtract'
include { BEDTOOLS_CONCAT                          } from '../../modules/bedtools/concat' 
include { BEDTOOLS_INTERSECT                       } from '../../modules/bedtools/intersect' 
include { BCFTOOLS_QUERY                           } from '../../modules/bcftools/query'
include { BCFTOOLS_SORT as BCFTOOLS_SORT2          } from '../../modules/bcftools/sort' 
include { BCFTOOLS_INDEX as BCFTOOLS_INDEX2        } from '../../modules/bcftools/index' 
include { DOWNLOAD_CYTOBAND                        } from '../../modules/ucsc/download.cytobands'
include { DOWNLOAD_REFGENE                         } from '../../modules/ucsc/download.refgene'
include { IGV_REPORT                               } from '../../modules/igv/igv_report1'
include { VCF_FOR_IGV                              } from '../../modules/jvarkit/vcf4igv'
include { LCR_DOWNLOAD                             } from '../../modules/lcr/download'


/*
List fractionate(List Lsrc,int count) {
	try {
		def L0 = Lsrc.collect() //clone
		def L = [];
		int i = 0;
		while(i< L0.size()) {
			def item = L0[i];
			if(!isBlank(item[0].status) && item[0].status=="case") {
				L.add(item);
				L0.remove(i);
				}
			else
				{
				++i;
				}
			}
		// sort using biggest files first, exomes at the end
		L0 = L0.sort{A,B->B[1].size() <=> A[1].size()}
		while((L.size()< count || count< 0) && !L0.isEmpty()) {
			L.add(L0.remove(0));
			}
		return L;
		}
	catch(Throwable err) {
		log.warn(String.valueOf(err.getMessage()));
		err.printStackTrace();
		throw err;
		}
	}*/


def fractionate(def Lsrc,def count) {
    try {
        def L0 = Lsrc.collect() // clone
        def L = []

        // Extract case items
        def cases = L0.findAll { item -> !isBlank(item[0].status) && item[0].status == "case" }.sort{A,B->A[1].name <=> B[1].name}
        L.addAll(cases)
        L0.removeAll(cases)

        // Sort using biggest files first, exomes at the end
        L0 = L0.sort { A, B -> B[1].size() <=> A[1].size() }

        // Fill up to count (or take all if count < 0)
        def needed = (count < 0) ? L0.size() : Math.max(0, count - L.size())
        L.addAll(L0.take(needed))

	/*
	if(count>0 && count < 20) {
		log.warn("###\nL=${L} N=${L.size()} count=${count}\n\n");
	}*/
        return L
    }
    catch (Throwable err) {
        log.warn(String.valueOf(err.getMessage()))
        err.printStackTrace()
        throw err
    }
}


def has_step(def steps,def search) {
	steps=steps.toString();
	if(steps.trim().isEmpty()) return true;
	return steps.split("[,]").contains("${search}");
	}

workflow {
	if(!workflow.stubRun) {
		validateParameters()
		}

	if( params.help ) {
		log.info(paramsHelp())
		exit 0
		}  else {
		// Print summary of supplied parameters
		log.info paramsSummaryLog(workflow)
		}



	def metadata = [id:"ultrares"]
	versions = channel.empty()
	multiqc  = channel.empty()


	if(params.fasta==null) {
			exit(-1, "undefined --fasta");
			}
	if(params.samplesheet==null) {
			exit(-1, "undefined --samplesheet");
			}

  /***************************************************
   *
   *  PREPARE FASTA REFERENCE
   *
   */
	PREPARE_ONE_REFERENCE(
			metadata.plus(
				with_bed : true,
				with_scatter : true,
				with_complement : true
				),
			channel.of(params.fasta)
				.map{f->file(f)}
				.map{f->[[id:f.baseName],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)



	/* no fastq samplesheet */
	READ_SAMPLESHEET(
        [arg_name:"samplesheet"],
        params.samplesheet
        )
	versions = versions.mix(READ_SAMPLESHEET.out.versions)

	META_TO_BAMS(
		metadata,
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		READ_SAMPLESHEET.out.samplesheet
		)
	versions = versions.mix(META_TO_BAMS.out.versions)

	all_references = META_TO_BAMS.out.bams
		.flatMap{_meta,_bam,_bai,fasta,fai,dict->[fasta,fai,dict]}
		.map{f->[f.name,f]}
		.groupTuple()
		.map{_name,files->files.sort()[0]}
		.collect()
		.map{htsfiles->[[id:"all_references"],htsfiles.sort()]}


	/***************************************************
	*
	*  MAKE PEDIGREE
	*
	*/
	META_TO_PED(
		metadata,
		channel.empty(),
		META_TO_BAMS.out.bams.map{meta,_bam,_bai,_fasta,_fai,_dict->meta}
		)
	versions = versions.mix(META_TO_PED.out.versions)

	/***************************************************
	*
	*  MAKE BED
	*
	*/
	if(params.bed==null) {
		bed = PREPARE_ONE_REFERENCE.out.scatter_bed
		}
	else if(params.bed=="exome") {
		/***************************************************
		*
		*  DOWNLOAD GTF
		*
		*/
		GTF_INPUT(
				metadata.plus([
					arg_name: "gtf",
					require_index: true,
					download: true,
					path: params.gtf
					]),
				PREPARE_ONE_REFERENCE.out.dict
				)
		versions = versions.mix(GTF_INPUT.out.versions)

		GTF_TO_EXOME(
			PREPARE_ONE_REFERENCE.out.fai,
			GTF_INPUT.out.gtf.map{meta,gtf,_tbi->[meta,gtf]}
			)
		versions = versions.mix(GTF_TO_EXOME.out.versions)

		bed  = GTF_TO_EXOME.out.bed
		}
	else
		{
		BEDTOOLS_INTERSECT(
			PREPARE_ONE_REFERENCE.out.fai,
			 channel.of(params.bed)
			 	.map{bedf->file(bedf)}
				.map{bedf->[[id:bedf.baseName],bedf]}
				.combine(PREPARE_ONE_REFERENCE.out.scatter_bed)
				.map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]}
			)
		versions = versions.mix(BEDTOOLS_INTERSECT.out.versions)
		bed = BEDTOOLS_INTERSECT.out.bed
		
		}

	bec_concat_ch = channel.empty()



	// add poly-NNN in the genome
	bec_concat_ch = bec_concat_ch.mix(PREPARE_ONE_REFERENCE.out.complement_bed)

	/***************************************************
	*
	* Download encode black list
	*
	*/
	ENCODE_BLACKLIST(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(ENCODE_BLACKLIST.out.versions)
	bec_concat_ch = bec_concat_ch.mix(ENCODE_BLACKLIST.out.bed)

	/***************************************************
	*
	* Download low complexity region
	*
	*/
	LCR_DOWNLOAD(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(LCR_DOWNLOAD.out.versions)
	bec_concat_ch = bec_concat_ch.mix(LCR_DOWNLOAD.out.tabix.map{meta,vcf,_tbi->[meta,vcf]})

	/**
	 * merge LCR and black-encode
	 */
	BEDTOOLS_CONCAT(
		bec_concat_ch
			.map{_meta,f->f}
			.collect()
			.map{f->[[id:"blackbed"],f.sort()]}
		)
	versions = versions.mix(BEDTOOLS_CONCAT.out.versions)


	BEDTOOLS_SUBTRACT(bed.combine(BEDTOOLS_CONCAT.out.bed).map{meta1,bed1,_meta2,bed2->[meta1,bed1,bed2]})
    versions = versions.mix(BEDTOOLS_SUBTRACT.out.versions)
    bed = BEDTOOLS_SUBTRACT.out.bed.toSortedList().map{array->array[0]}


	BEDTOOLS_MAKEWINDOWS( bed )
  	versions = versions.mix(BEDTOOLS_MAKEWINDOWS.out.versions)

	/* if it's an exome , group the small genome together in BED */
	BED_CLUSTER(
		PREPARE_ONE_REFERENCE.out.dict,
		BEDTOOLS_MAKEWINDOWS.out.bed
		)
	versions = versions.mix(BED_CLUSTER.out.versions)
	bed = BED_CLUSTER.out.bed
		.map{_meta,bedf->bedf}
		.map{f->(f instanceof List)?f:[f]}
		.flatMap()
		.map{bedf->[[id:bedf.baseName],bedf]}


	bams_list10   = META_TO_BAMS.out.bams
		.map{meta,bam,bai,_fasta,_fai,_dict->[meta,bam,bai]}
		.collect(flat:false)
		.flatMap{r->fractionate(r,("${params.iter_10_n_bams}" as int))}
		.map{_meta,bam,_bai->bam}
		.map{f->"${f.toRealPath()}"}
		.collectFile(name: 'list10.list', newLine: true, sort:true)
		.map{f->[[id:"list10"],f]}


	bams_list100   = META_TO_BAMS.out.bams
		.map{meta,bam,bai,_fasta,_fai,_dict->[meta,bam,bai]}
		.collect(flat:false)
		.flatMap{r->fractionate(r,100)}
		.map{_meta,bam,_bai->bam}
		.map{f->"${f.toRealPath()}"}
		.collectFile(name: 'list100.list', newLine: true, sort:true)
		.map{f->[[id:"list100"],f]}


	bams_list250   = META_TO_BAMS.out.bams
		.map{meta,bam,bai,_fasta,_fai,_dict->[meta,bam,bai]}
		.collect(flat:false)
		.flatMap{r->fractionate(r,250)}
		.map{_meta,bam,_bai->bam}
		.map{f->"${f.toRealPath()}"}
		.collectFile(name: 'list250.list', newLine: true, sort:true)
		.map{f->[[id:"list250"],f]}


	bams_list500   = META_TO_BAMS.out.bams
		.map{meta,bam,bai,_fasta,_fai,_dict->[meta,bam,bai]}
		.collect(flat:false)
		.flatMap{r->fractionate(r,500)}
		.map{_meta,bam,_bai->bam}
		.map{f->"${f.toRealPath()}"}
		.collectFile(name: 'list500.list', newLine: true, sort:true)
		.map{f->[[id:"list500"],f]}

	
	bams_list1000   = META_TO_BAMS.out.bams
		.map{meta,bam,bai,_fasta,_fai,_dict->[meta,bam,bai]}
		.collect(flat:false)
		.flatMap{r->fractionate(r,1000)}
		.map{_meta,bam,_bai->bam}
		.map{f->"${f.toRealPath()}"}
		.collectFile(name: 'list1000.list', newLine: true, sort:true)
		.map{f->[[id:"list1000"],f]}

	bams_listALL   = META_TO_BAMS.out.bams
		.map{meta,bam,bai,_fasta,_fai,_dict->[meta,bam,bai]}
		.collect(flat:false)
		.flatMap{r->fractionate(r,-1)}
		.map{_meta,bam,_bai->bam}
		.map{f->"${f.toRealPath()}"}
		.collectFile(name: 'list_all.list', newLine: true, sort:true)
		.map{f->[[id:"list_all"],f]}


	/***************************************************
	*
	*  LOCATE GNOMAD
	*
	*/
    GNOMAD_INPUT(
      metadata.plus([
        arg_name : "gnomad",
        path: params.gnomad,
        require_index : true,
        required : true,
        unique : true
        ])
      )
    versions = versions.mix(GNOMAD_INPUT.out.versions)
	/***************************************************
	*
	*  FILTER JVARKIT
	*
	*/
	if(params.jvarkit_filter!=null) {
		jvarkit_filter = channel.of(params.jvarkit_filter)
			.map{f->file(f)}
			.map{f->[[id:f.baseName],f]}
			.toSortedList()
			.map{array->array[0]}
		}
	else
		{
		jvarkit_filter = META_TO_PED.out.select_code
		}
	
	/***************************************************
	*
	* DOWNLOAD SNPEFF
	*
	*/
	SNPEFF_DOWNLOAD(PREPARE_ONE_REFERENCE.out.fai
			.map{meta,_fai->[meta,file(params.snpeff_database_directory)]}
		)
	versions = versions.mix(SNPEFF_DOWNLOAD.out.versions)

	other_params = [
		with_snpeff : parseBoolean(params.with_snpeff),
		with_norm : parseBoolean(params.with_norm),
		with_gnomad : parseBoolean(params.with_gnomad),
		with_alphamissense : (parseBoolean(params.with_alphamissense) && 
				params.local_alphamissense!=null && 
				(params.alphamissense_treshold as double) > 0.0
				),
		with_phyloPBigWig : (parseBoolean(params.with_phyloPBigWig) &&  params.local_phyloPBigWig!=null ),
		with_bed: true
		]
	
	pedigree_ch = META_TO_PED.out.pedigree_gatk
			.toSortedList()
			.map{array->array[0]}


	if(other_params.with_alphamissense==true) {
		alpha_missense = [[id:"alphamissense"], file("${params.local_alphamissense}"), file("${params.local_alphamissense}.tbi") ]
		}
	else
		{
		alpha_missense = [[id:"noalphamissense"],[],[] ]
		}


	if(other_params.with_phyloPBigWig==true) {
		phylop_ch = [[id:"phyloPBigWig"], file("${params.local_phyloPBigWig}") ]
		}
	else
		{
		phylop_ch = [[id:"no_phyloPBigWig"],[]]
		}

	iter_out = bed

	if(has_step(params.steps,"10")) {
		ITER_10(
			metadata.plus([id:"list10"]).plus(other_params),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			all_references.toSortedList().map{array->array[0]},
			SNPEFF_DOWNLOAD.out.database,
			pedigree_ch,
			GNOMAD_INPUT.out.vcf.toSortedList().map{array->array[0]},
			jvarkit_filter,
			alpha_missense,
			phylop_ch,
			iter_out,
			bams_list10
			)
		versions = versions.mix(ITER_10.out.versions)
		multiqc = multiqc.mix(ITER_10.out.multiqc)
		iter_out = ITER_10.out.bed
		}

	if(has_step(params.steps,"100")) {
		ITER_100(
			metadata.plus([id:"list100"]).plus(other_params),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			all_references,
			SNPEFF_DOWNLOAD.out.database,
			pedigree_ch,
			GNOMAD_INPUT.out.vcf.toSortedList().map{array->array[0]},
			jvarkit_filter,
			alpha_missense,
			phylop_ch,
			iter_out,
			bams_list100
			)
		versions = versions.mix(ITER_100.out.versions)
		multiqc = multiqc.mix(ITER_100.out.multiqc)
		iter_out = ITER_100.out.bed
		}

	if(has_step(params.steps,"250")) {
		ITER_250(
			metadata.plus([id:"list250"]).plus(other_params),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			all_references,
			SNPEFF_DOWNLOAD.out.database,
			pedigree_ch,
			GNOMAD_INPUT.out.vcf.toSortedList().map{array->array[0]},
			jvarkit_filter,
			alpha_missense,
			phylop_ch,
			iter_out,
			bams_list250
			)
		versions = versions.mix(ITER_250.out.versions)
		multiqc = multiqc.mix(ITER_250.out.multiqc)
		iter_out = ITER_250.out.bed
		}

	if(has_step(params.steps,"500")) {
		ITER_500(
			metadata.plus([id:"list500"]).plus(other_params),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			all_references,
			SNPEFF_DOWNLOAD.out.database,
			pedigree_ch,
			GNOMAD_INPUT.out.vcf.toSortedList().map{array->array[0]},
			jvarkit_filter,
			alpha_missense,
			phylop_ch,
			iter_out,
			bams_list500
			)
		versions = versions.mix(ITER_500.out.versions)
		multiqc = multiqc.mix(ITER_500.out.multiqc)
		iter_out = ITER_500.out.bed
		}

	if(has_step(params.steps,"1000")) {
		ITER_1000(
			metadata.plus([id:"list1000"]).plus(other_params),
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			all_references,
			SNPEFF_DOWNLOAD.out.database,
			pedigree_ch,
			GNOMAD_INPUT.out.vcf.toSortedList().map{array->array[0]},
			jvarkit_filter,
			alpha_missense,
			phylop_ch,
			iter_out,
			bams_list1000
			)
		versions = versions.mix(ITER_1000.out.versions)
		multiqc = multiqc.mix(ITER_1000.out.multiqc)
		iter_out = ITER_1000.out.bed
		}

	ITER_ALL(
		metadata.plus([id:"list_all"]).plus(other_params).plus([with_bed:false]),
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		all_references,
		SNPEFF_DOWNLOAD.out.database,
		pedigree_ch,
		GNOMAD_INPUT.out.vcf.toSortedList().map{array->array[0]},
		jvarkit_filter,
		alpha_missense,
		phylop_ch,
		iter_out,
		bams_listALL
		)
	versions = versions.mix(ITER_ALL.out.versions)
	multiqc = multiqc.mix(ITER_ALL.out.multiqc)

	JVARKIT_FILTER_LOWQUAL(ITER_ALL.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
	versions = versions.mix(JVARKIT_FILTER_LOWQUAL.out.versions)

	/**
	 * VCF for IGV (only works for bam mapped on same reference ?) 
	 */
	if( params.samplesheet.endsWith(".csv") || params.samplesheet.endsWith(".tsv")) {
		VCF_FOR_IGV(
			PREPARE_ONE_REFERENCE.out.fasta,
			PREPARE_ONE_REFERENCE.out.fai,
			PREPARE_ONE_REFERENCE.out.dict,
			[[id:"samplesheet"],file("${params.samplesheet}")],
			JVARKIT_FILTER_LOWQUAL.out.vcf
			)
		versions = versions.mix(VCF_FOR_IGV.out.versions)
		}

	if(parseBoolean(params.with_vcf2table)) {
	VCF_TO_HTML(
		META_TO_PED.out.pedigree,
		JVARKIT_FILTER_LOWQUAL.out.vcf
		)
	versions = versions.mix(VCF_TO_HTML.out.versions)
	VCF_TO_TXT(
		META_TO_PED.out.pedigree,
		JVARKIT_FILTER_LOWQUAL.out.vcf
		)
	versions = versions.mix(VCF_TO_TXT.out.versions)
	}

	
	DOWNLOAD_CYTOBAND(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(DOWNLOAD_CYTOBAND.out.versions)
	DOWNLOAD_REFGENE(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(DOWNLOAD_REFGENE.out.versions)

	BCFTOOLS_SORT2(JVARKIT_FILTER_LOWQUAL.out.vcf)
	versions = versions.mix(BCFTOOLS_SORT2.out.versions)

	BCFTOOLS_INDEX2(BCFTOOLS_SORT2.out.vcf)
	versions = versions.mix(BCFTOOLS_INDEX2.out.versions)


	GROUP_BY_GENE(
		META_TO_PED.out.cases,
		META_TO_PED.out.controls,
		BCFTOOLS_INDEX2.out.vcf.map{meta,vcf,_tbi->[meta,vcf]}
		)
	versions = versions.mix(GROUP_BY_GENE.out.versions)

	/** igv report is broken for now */
	if(parseBoolean(params.with_igv_report)) {
	BCFTOOLS_QUERY(BCFTOOLS_INDEX2.out.vcf.map{meta,vcf,_tbi->[meta,vcf]})
	versions = versions.mix(BCFTOOLS_QUERY.out.versions)

	ch1 = BCFTOOLS_QUERY.out.output
		.map{_meta,f->f}
		.splitCsv(header:false,sep:'\t')
		.map{v->[
			id : String.join("_",v[0],v[1],v[2],v[3]),
			contig: v[0],
			start : v[1],
			end : v[2],
			ref: v[3]
			]}
		.combine(META_TO_BAMS.out.bams
			.filter{meta,_bam,_bai,_fasta,_fai,_dict->meta.status=="case"}
			)
		.filter{"A"=="B"} //TODO, handle multi fasta

	IGV_REPORT(
		PREPARE_ONE_REFERENCE.out.fasta,
		PREPARE_ONE_REFERENCE.out.fai,
		PREPARE_ONE_REFERENCE.out.dict,
		DOWNLOAD_CYTOBAND.out.bed,
		DOWNLOAD_REFGENE.out.tabix,
		[[id:"no_sample"],[]],
		META_TO_PED.out.pedigree,
		BCFTOOLS_INDEX2.out.vcf,
		ch1
		)
	versions = versions.mix(IGV_REPORT.out.versions)
	}
	
	README(
		metadata,
		jvarkit_filter
		)
	
	runOnComplete(workflow);
}


process README {
executor "local"
input:
	val(meta)
	tuple val(meta2),path(select_code)
output:
	tuple val(meta),path("README.md"),emit:readme
script:
"""

cat << '__EOF__' >> README.md

## Regions of interest

The following regions are ignored:

  - variants overlaping the Encode "blacklist" BED
  - variants overlaping the Low Complexity Regions (LCR) BED
  - variants overlaping the poly-N regions of the genome

__EOF__


if ${select_code?true:false}
then
cat << '__EOF__' >> README.md


## Variant Filtration


VCF was filtered with jvarkit:vcffilterjdk using the following code :
<pre>
__EOF__

cat "${select_code}" >> README.md

cat << '__EOF__' >> README.md
</pre>
__EOF__

fi

if ${parseBoolean(params.with_norm)}
then

cat << '__EOF__' >> README.md

Variants are normalized (multi-allelic to di-allelic) using `bcftools norm`. The variant with a "Spanning deletion" as the ALT allele are removed.

__EOF__

fi

cat << '__EOF__' >> README.md
variants are filtered using gnomad "${params.gnomad}" and <code>jvarkit/vcfgnomad<code>.

Gnomad Population: <b>${params.gnomad_af_population}</b>
Gnomad Frequency: <b>${params.gnomad_af}</b>
__EOF__


cat << '__EOF__' >> README.md

# Output

  - <code>*.list_all.genes.bed</code> contient la liste des genes trouves.
  - <code>*.list_all.sort.vcf.gz</code> les variants trouves, sous forme de fichier VCF
  - <code>*.list_all.table.html</code> les variants trouves, sous forme de table html a ouvrir dans un navigateur web
  - <code>*.list_all.table.txt</code> les variants trouves, sous forme de table en texte.
  - <code>pipeline_info</code> meta data about the pipeline
  - <code>IGV/*</code> context of the variants viewed as web-IGV

<pre>
|-- ${params.prefix}.list_all.genes.bed
|-- ${params.prefix}.list_all.sort.vcf.gz
|-- ${params.prefix}.list_all.table.html
|-- ${params.prefix}.list_all.table.txt
|-- IGV
|   |-- chr1_9377032_9377032_A.igv.html
|   |-- chr1_130007156_130007156_C.igv.html
|   |-- chr1_20570747_20570747_G.igv.html
|   |-- chr1_56584558_56584558_G.igv.html
|   +-- chr1_36235043_36235043_G.igv.html
+-- pipeline_info
    +-- execution_report_2025-11-29_22-00-43.html
</pre>
__EOF__

"""
}
