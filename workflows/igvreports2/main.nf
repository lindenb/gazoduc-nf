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


include { runOnComplete                            } from '../../modules/utils/functions.nf'
include { parseBoolean                             } from '../../modules/utils/functions.nf'
include { isBlank                                  } from '../../modules/utils/functions.nf'
include { jvarkitJar                               } from '../../modules/utils/functions.nf'
include { removeCommonSuffixes                     } from '../../modules/utils/functions.nf'
include { DOWNLOAD_CYTOBAND                        } from '../../modules/ucsc/download.cytobands'
include { DOWNLOAD_REFGENE                         } from '../../modules/ucsc/download.refgene'
include { FAI_TO_BUILD                             } from '../../modules/samtools/fai2build'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_HTML      } from '../../modules/jvarkit/vcf2table'
include { JVARKIT_VCF_TO_TABLE as VCF_TO_TXT       } from '../../modules/jvarkit/vcf2table'
include { MULTIQC                                  } from '../../modules/multiqc'
include { COMPILE_VERSIONS                         } from '../../modules/versions/main.nf'


workflow {
	def metadata = [id : "igv_report"]
	def versions = channel.empty()
	def multiqc = channel.empty()


	def pedigree = [[id:"pedigree"],(isBlank(params.pedigree)?([]):file("${params.pedigree}"))];
	
	if(params.json==null) {
		log.error("undefined --json");
		System.exit(-1);
		}
	
	bams_ch = channel.empty()
	if(params.samplesheet!=null) {
		bams_ch  = channel.fromPath(params.samplesheet)
			.splitCsv(header:true,sep:',')
			.map{row->{
				if(isBlank(row.bam)) {
					throw new IllegalArgumentException("property 'bam' missing in ${params.samplesheet} : ${row}");
					}
				def bai = row.bai
				if(isBlank(bai)) {
					bai = "${row.bam}${row.bam.endsWith(".cram")?".crai":".bai"}";
					}
				def sample = row.sample
				if(isBlank(sample)) {
					sample = row.id
					if(isBlank(sample)) {
						sample = removeCommonSuffixes(file(row.bam).name);
						}
					}
				
				def id = row.id
				if(isBlank(id)) {
					id = "${row}".md5();
					}
				return [id:"${id}",sample:"${sample}",bam:"${row.bam}",bai:"${bai}"];
				}
			}.collect()
		}

	dispatch1 = channel.fromPath(params.json)
		.splitJson()
		.map{obj1->{
			def obj = obj1.clone();
			// check object contains fasya
			if(isBlank(obj.fasta)) {
				if(isBlank(params.fasta)) {
					throw new IllegalArgumentException("undefined '--fasta' ");
					}
				obj.fasta = "${params.fasta}"
				log.warn("missing property 'fasta' in ${obj} , using default ${params.fasta}");
				}
			obj.fasta_id = file(params.fasta).toRealPath().toString().md5();

			if(isBlank(obj.fai)) {
				obj.fai = "${obj.fasta}.fai"
				}
			if(isBlank(obj.dict)) {
				obj.dict = "${file(obj.fasta).getParent()}/${file(obj.fasta).getBaseName()}.dict";
				}
			
			if(!isBlank(obj.interval)) {
				def tokens = "${obj.interval}".split(":");
				if(tokens.size()!=2)  throw new IllegalArgumentException("property 'interval' should contain a colon ${obj}");
				obj.contig = "${tokens[0]}";
				tokens = "${tokens[1]}".split("[\\-]");
				if(tokens.size()==1) {
					obj.start = (tokens[0] as int);
					obj.end = obj.start;
					}
				else if(tokens.size()==2) {
					obj.start = (tokens[0] as int);
					obj.end = (tokens[1] as int);
					}
				else
					{
 					throw new IllegalArgumentException("multiple hyphen in interal of ${obj}");
					}
				}

			if(isBlank(obj.contig)) {
				throw new IllegalArgumentException("undefined property 'contig' in ${obj} ");
				}
				
			if(obj.position!=null && obj.start==null && obj.end==null) {
				if(!(obj.position instanceof Number)) throw new IllegalArgumentException("property 'position' is not a number ");
				obj.start = obj.position;
				obj.end = obj.position;
				}
			else if(obj.position==null && obj.start!=null && obj.end!=null) {
				if(!(obj.start instanceof Number)) throw new IllegalArgumentException("property 'start' is not a number in ${obj}");
				if(!(obj.end instanceof Number)) throw new IllegalArgumentException("property 'end' is not a number in ${obj}");
				if(obj.start> obj.end) throw new IllegalArgumentException("property 'start'> 'end' in ${obj}");
				}
			else 
				{
				throw new IllegalArgumentException("need 'position' or start/end in ${obj} ");
				}

			if(obj.interval==null) {
				obj.interval = "${obj.contig}:${obj.start}-${obj.end}"
				}

			if(isBlank(obj.title)) {
				obj.title="${obj.interval}"
				}
			if(isBlank(obj.description)) {
				obj.description="${obj.interval}"
				}
			if(isBlank(obj.id)) {
				obj.id = "${obj.contig.replaceAll("[^A-Za-z0-9]+","_")}_${obj.start}_${obj.end}." + "${obj}".md5();
				}

			if(obj.flanking==null) {
				obj.flanking  = "${params.flanking}"
				}

			if(obj.info_columns==null) {
				obj.info_columns = "${params.info_columns}"
				}
			
			if(obj.vcf==null && !isBlank(params.vcf)) {
				obj.vcf = "${params.vcf}"
				}

			return obj;
			}}
			.filter{row->row.enabled==null || parseBoolean(row.enabled)}
			.branch{row->
					with_bam : row.bams!=null && (row.bams instanceof List) && row.bams.size()>1
					without_bam : true
				}

		targets_ch = dispatch1.without_bam.map{obj->{
			if(params.samplesheet==null) throw new IllegalArgumentException("--samplesheet is undefined and there is no property 'bams' in ${obj}");
			return obj;
			}}.combine(bams_ch.map{files->[files]}) //protect from combine
			.map{obj,array->obj.plus(bams:array)}
			.mix(dispatch1.with_bam)
			

		targets_ch = targets_ch.map{obj1->
			def obj = obj1.clone();


			if(obj.bams==null) throw new IllegalArgumentException("missing property 'bams' in ${obj} ");
			if(!(obj.bams instanceof List)) throw new IllegalArgumentException("'bams' is not an instance of List in ${obj} ");
			def i=0;
			/* if there is a regex, put the bam matching the regex in this new list */
			def L = [];
			for(i=0;i< obj.bams.size();i++) {
				def bam_i = obj.bams[i];
				if(!(bam_i instanceof Map)) throw new IllegalArgumentException("'${bam_i}' is not an instance of Map in ${obj} ");
				if(isBlank(bam_i.bam)) throw new IllegalArgumentException("property 'bam' is missing in ${bam_i} ");
				if(isBlank(bam_i.bai)) {
					bam_i.bai = "${bam_i.bam}${bam_i.bam.endsWith(".cram")?".crai":".bai"}";
					}
				
				if(isBlank(bam_i.sample)) {
					bam_i.sample = removeCommonSuffixes(file(bam_i.bam).name);
					}
				if(isBlank(bam_i.id)) {
					bam_i.id = bam_i.sample;
					}
				if(!isBlank(obj.regex) && java.util.regex.Pattern.compile("${obj.regex}").matcher("${obj.bam}").find()) {
					L.add(bam_i);
					}
				}
			/** some bams where filtered by the regex */
			if(!isBlank(obj.regex) && L.size()!= obj.bams.size()) {
				if(L.isEmpty()) {
					log.warn("No more valid bam in ${obj} regex ${obj.regex}.");
					}
				obj.bams = L;
				}
			return obj;
			}
			.filter{obj->obj.bams.size()>0}	

		minibam_ch = targets_ch
		minivcf_ch = targets_ch
		
		

		all_references = targets_ch
			.map{obj->[obj.fasta_id,file(obj.fasta),file(obj.fai),file(obj.dict)]}
			.groupTuple()
			.map{ref_id,fastas,fais,dicts->[[id:ref_id,fasta_id:ref_id],fastas.sort()[0],fais.sort()[0],dicts.sort()[0]]}

		FAI_TO_BUILD(all_references.map{meta,_fasta,fai,_dict->[meta,fai]})
		versions = versions.mix(FAI_TO_BUILD.out.versions)
		
	

		all_references = FAI_TO_BUILD.out.csv
			.splitCsv(header:true,sep:',')
			.join(all_references)
			.map{meta,row,fasta,fai,dict->[row.plus(meta),fasta,fai,dict]}

		all_references
			.combine(targets_ch) 
			.filter{meta,fasta,fai,dict, json_obj->[]}

		


		DOWNLOAD_CYTOBAND(all_references.map{meta,_fasta,_fai,dict->[meta,dict]})
		versions = versions.mix(DOWNLOAD_CYTOBAND.out.versions)
		
		DOWNLOAD_REFGENE(all_references.map{meta,_fasta,_fai,dict->[meta,dict]})
		versions = versions.mix(DOWNLOAD_REFGENE.out.versions)


		targets_ch  = targets_ch
			.combine(DOWNLOAD_CYTOBAND.out.tabix)
			.filter{meta1,meta2,tabix1,tbi1->meta1.fasta_id==meta2.fasta_id}
			.combine(DOWNLOAD_REFGENE.out.tabix)
			.filter{meta1,meta2,tabix1,tbi1,meta3,tabix2,tbi2->meta1.fasta_id==meta3.fasta_id}
			.multiMap{meta1,meta2,tabix1,tbi1,meta3,tabix2,tbi2->
				fasta: [[id:meta1.fasta_id,ucsc_name: meta1.ucsc_name],file(meta1.fasta)]
				fai: [[id:meta1.fasta_id,ucsc_name: meta1.ucsc_name],file(meta1.fai)]
				dict: [[id:meta1.fasta_id,ucsc_name: meta1.ucsc_name],file(meta1.dict)]
				cytobands : [meta2, tabix1]
				refgene : [meta3, tabix2]
				bams: [meta1.findAll{k,v->!k.matches("(bams|vcf|fasta|fai|dict)")}, meta1.bams.collect{O->file(O.bam)},meta1.bams.collect{O->file(O.bai)}]
				vcf:[[id:meta1.id], (isBlank(meta1.vcf)?([]):file("${meta1.vcf}")), (isBlank(meta1.vcf)?([]):file("${meta1.vcf}${meta1.vcf.endsWith(".bcf")?".csi":".tbi"}"))]
				}
	
		APPLY_IGVREPORT(
			targets_ch.fasta,
			targets_ch.fai,
			targets_ch.dict,
			targets_ch.cytobands,
			targets_ch.refgene,
			targets_ch.vcf,
			pedigree,
			targets_ch.bams
			)
		versions = versions.mix(APPLY_IGVREPORT.out.versions)
	
	
	if(parseBoolean(params.with_minibam)) {
			dispatch2_ch = minibam_ch
				.flatMap{meta->
					def i=0;
					def L=[];
					for(i=0;i< meta.bams.size();i++) {
						def sam = meta.bams[i];
						def row = [[id:sam.sample, fasta_id:meta.fasta_id],file(sam.bam),file(sam.bai),file(meta.fasta),file(meta.fai),"${meta.contig}\t${(meta.start as int)-1}\t${meta.end}"];
						L.add(row);
						}
					return L;
					}
				.groupTuple()
				.map{meta,bams,bais,fastas,fais,beds->[meta,bams.sort()[0],bais.sort()[0],fastas.sort()[0],fais.sort()[0],beds.sort()]}
				.multiMap{meta,bam,bai,fasta,fai,beds->
					fasta: [[id:"fasta"],fasta]
					fai: [[id:"fai"],fai]
					bam: [meta,bam,bai]
					bed: [[id:"bed"],beds]
					}
			MAKE_MINIBAM(
				dispatch2_ch.fasta,
				dispatch2_ch.fai,
				dispatch2_ch.bam,
				dispatch2_ch.bed
				)
			versions = versions.mix(MAKE_MINIBAM.out.versions)
			minibams_ch = MAKE_MINIBAM.out.bam
			}
	else	
		{
			minibams_ch =  channel.empty()
		}

	
	if(parseBoolean(params.with_minivcf)) {
		MAKE_MINIVCF(
			minivcf_ch
			.filter{meta->!isBlank(meta.vcf)}
			.map{meta->[[id:removeCommonSuffixes(file("${meta.vcf}").name)], file("${meta.vcf}"), file("${meta.vcf}${meta.vcf.endsWith(".bcf")?".csi":".tbi"}"), "${meta.contig}\t${(meta.start as int)-1}\t${meta.end}" ]}
			.groupTuple()
			.map{meta,vcfs,tbis,beds->[meta,vcfs.sort()[0],tbis.sort()[0],beds.sort()]}
			)
		versions = versions.mix(MAKE_MINIVCF.out.versions)
		minivcf_ch = MAKE_MINIVCF.out.vcf

	

		VCF_TO_HTML(
			pedigree,
			minivcf_ch
			)
		versions = versions.mix(VCF_TO_HTML.out.versions)
		VCF_TO_TXT(
			pedigree,
			minivcf_ch
			)
		versions = versions.mix(VCF_TO_TXT.out.versions)
		minivcf_ch = minivcf_ch.mix(VCF_TO_HTML.out.table)
		minivcf_ch = minivcf_ch.mix(VCF_TO_TXT.out.table)
		}
	else
		{
		minivcf_ch =  channel.empty()
		}
		


	ZIPIT(
			APPLY_IGVREPORT.out.html.map{meta,f->f}.collect().map{files->[[id:"pages"],files.sort()]},
			APPLY_IGVREPORT.out.row.map{meta,f->f}.collect().map{files->[[id:"rows"],files.sort()]},
			minibams_ch.map{meta,f->f}.collect().map{files->[[id:"bams"],files.sort()]}.ifEmpty([[id:"nobam"],[]]),
			minivcf_ch.map{meta,f->f}.collect().map{files->[[id:"vcfs"],files.sort()]}.ifEmpty([[id:"vcf"],[]])
		)
	versions = versions.mix(ZIPIT.out.versions)



	COMPILE_VERSIONS(versions.collect().map{it.sort()})

	MULTIQC(
		[[id:"noconfig"],[]],
		multiqc.map{meta,f->f}
			.mix(COMPILE_VERSIONS.out.multiqc)
			.collect()
			.map{files->[[id:"igvregport"],files.sort()]}
		)
	}

runOnComplete(workflow)

process MAKE_IGV_SESSION {
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
	tuple val(meta4),path(cytoband)
	tuple val(meta5),path(refgene)
	tuple val(meta6),path(vcf),path(vcfidx)
	tuple val(meta7),path(pedigree)
	tuple val(meta ),path(bams),path(bai)
script:
	def prefix = task.ext.prefix?:"${meta.id}.igv_session"
"""
cat << __EOF__ > ${prefix}.xml
<?xml version="1.0" encoding="UTF-8" standalone="no"?>
<Session genome="${fasta.toRealPath()}" locus="${meta.contig}:${meta.start}-${meta.end}" version="8">
    <Resources>
		${bams.collect{f->"<Resource path=\"${f.toRealPath()}\" type=\"\" />"}.join("\n")}
        <Resource path="/LAB-DATA/GLiCID/projects/ITX/commun/PF/NTS-451_Dragen_Barc_HEARST/20260112PERRET/20260112PERRET_14CM3922/20260112PERRET_14CM3922.hard-filtered.vcf.gz" type="vcf"/>
        <Resource path="/LAB-DATA/GLiCID/projects/ITX/commun/PF/NTS-440_NGS-WG_Barc_DAVD/analyse/DAVD_123095-CD28711/germline_seq/DAVD_123095-CD28711.cram" type="cram"/>
        <Resource path="/LAB-DATA/GLiCID/projects/ITX/commun/PF/NTS-451_Dragen_Barc_HEARST/20260112PERRET/20260112PERRET_14CM3922/20260112PERRET_14CM3922.cram" type="cram"/>
    </Resources>
    <Panel height="49" name="DataPanel" width="1350">
        <Track attributeKey="20260112PERRET_14CM3922.hard-filtered.vcf.gz" clazz="org.broad.igv.variant.VariantTrack" displayMode="EXPANDED" featureVisibilityWindow="100000" fontSize="10" groupByStrand="false" id="/LAB-DATA
/GLiCID/projects/ITX/commun/PF/NTS-451_Dragen_Barc_HEARST/20260112PERRET/20260112PERRET_14CM3922/20260112PERRET_14CM3922.hard-filtered.vcf.gz" name="20260112PERRET_14CM3922.hard-filtered.vcf.gz" siteColorMode="ALLELE_FREQUE
NCY" visible="true"/>
    </Panel>
    <Panel height="746" name="Panel1777416120989" width="1350">
        <Track attributeKey="DAVD_123095-CD28711.cram Coverage" autoScale="true" clazz="org.broad.igv.sam.CoverageTrack" fontSize="10" id="/LAB-DATA/GLiCID/projects/ITX/commun/PF/NTS-440_NGS-WG_Barc_DAVD/analyse/DAVD_123095
-CD28711/germline_seq/DAVD_123095-CD28711.cram_coverage" name="DAVD_123095-CD28711.cram Coverage" snpThreshold="0.2" visible="true">
            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false" maximum="30.0" minimum="0.0" type="LINEAR"/>
        </Track>
        <Track attributeKey="DAVD_123095-CD28711.cram Junctions" autoScale="true" clazz="org.broad.igv.sam.SpliceJunctionTrack" fontSize="10" groupByStrand="false" height="60" id="/LAB-DATA/GLiCID/projects/ITX/commun/PF/NTS
-440_NGS-WG_Barc_DAVD/analyse/DAVD_123095-CD28711/germline_seq/DAVD_123095-CD28711.cram_junctions" maxdepth="1" name="DAVD_123095-CD28711.cram Junctions" visible="true"/>
        <Track attributeKey="DAVD_123095-CD28711.cram" clazz="org.broad.igv.sam.AlignmentTrack" color="185,185,185" displayMode="EXPANDED" experimentType="OTHER" fontSize="10" id="/LAB-DATA/GLiCID/projects/ITX/commun/PF/NTS
-440_NGS-WG_Barc_DAVD/analyse/DAVD_123095-CD28711/germline_seq/DAVD_123095-CD28711.cram" name="DAVD_123095-CD28711.cram" visible="true">
            <RenderOptions duplicatesOption="FILTER"/>
        </Track>
    </Panel>
    <Panel height="956" name="Panel1777416252216" width="1350">
        <Track attributeKey="20260112PERRET_14CM3922.cram Coverage" autoScale="true" clazz="org.broad.igv.sam.CoverageTrack" fontSize="10" id="/LAB-DATA/GLiCID/projects/ITX/commun/PF/NTS-451_Dragen_Barc_HEARST/20260112PERRE
T/20260112PERRET_14CM3922/20260112PERRET_14CM3922.cram_coverage" name="20260112PERRET_14CM3922.cram Coverage" snpThreshold="0.2" visible="true">
            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false" maximum="47.0" minimum="0.0" type="LINEAR"/>
        </Track>
        <Track attributeKey="20260112PERRET_14CM3922.cram Junctions" autoScale="true" clazz="org.broad.igv.sam.SpliceJunctionTrack" fontSize="10" groupByStrand="false" height="60" id="/LAB-DATA/GLiCID/projects/ITX/commun/PF
/NTS-451_Dragen_Barc_HEARST/20260112PERRET/20260112PERRET_14CM3922/20260112PERRET_14CM3922.cram_junctions" maxdepth="1" name="20260112PERRET_14CM3922.cram Junctions" visible="true"/>
        <Track attributeKey="20260112PERRET_14CM3922.cram" clazz="org.broad.igv.sam.AlignmentTrack" color="185,185,185" displayMode="EXPANDED" experimentType="OTHER" fontSize="10" id="/LAB-DATA/GLiCID/projects/ITX/commun/PF
/NTS-451_Dragen_Barc_HEARST/20260112PERRET/20260112PERRET_14CM3922/20260112PERRET_14CM3922.cram" name="20260112PERRET_14CM3922.cram" visible="true">
            <RenderOptions duplicatesOption="FILTER"/>
        </Track>
    </Panel>
    <Panel height="22" name="FeaturePanel" width="1350">
        <Track attributeKey="Reference sequence" clazz="org.broad.igv.track.SequenceTrack" fontSize="10" id="Reference sequence" name="Reference sequence" sequenceTranslationStrandValue="+" shouldShowTranslation="false" vis
ible="true"/>
    </Panel>
    <PanelLayout dividerFractions="0.07786259541984733,0.3801526717557252,0.9587786259541985"/>
    <HiddenAttributes>
        <Attribute name="DATA FILE"/>
        <Attribute name="DATA TYPE"/>
        <Attribute name="NAME"/>
    </HiddenAttributes>
</Session>
__EOF__
"""
}


process APPLY_IGVREPORT {
tag "${meta.interval}"
label "process_single"
conda "${moduleDir}/../../conda/igv-reports.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta3),path(dict)
	tuple val(meta4),path(cytoband)
	tuple val(meta5),path(refgene)
	tuple val(meta6),path(vcf),path(vcfidx)
	tuple val(meta7),path(pedigree)
	tuple val(meta ),path(bams),path(bai)
output:
	tuple val(meta),path("*.report.html"),emit:html
	tuple val(meta),path("*.row.html"),emit:row
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}"
	def jvm = task.ext.jvm?:"-Xmx${task.memory.giga}g  -XX:-UsePerfData -Djava.io.tmpdir=TMP"
	def jvarkit =  task.ext.jvarkit?:"java ${jvm} -jar ${jvarkitJar()} "
	def info_columns = task.ext.info_columns?:"${meta.info_columns}"
	def showSoftClips = parseBoolean(task.ext.showSoftClips?:true)
    def showInsertions = parseBoolean(task.ext.showInsertions?:true)    
"""
hostname 1>&2
mkdir -p TMP

echo "${meta.contig}\t${(meta.start as int)-1}\t${meta.end}" > TMP/jeter.bed

cat << EOF | grep -v '^\$' > TMP/jeter.list
${bams.join("\n")}
EOF

echo '[' > TMP/tracks.json

if ${refgene?true:false}
then

cat << EOF >> TMP/tracks.json
{
"name":"RefGene",
"url":"${refgene}",
"format": "refgene",
"type":"annotation"
},
EOF

fi

if ${vcf?true:false}
then

cat << EOF >> TMP/tracks.json
{
"name":"${vcf.name}",
"url":"${vcf}",
"format": "vcf",
"type":"variant",
"indexURL": "${vcfidx}"
},
EOF

fi


##
## for a list of properties
## see https://github.com/igvteam/igv.js/blob/aeab8fc17433703c4cae8b9dc8ffc303ec689ea8/js/bam/alignmentTrack.js#L30 
##
cat << 'EOF' > TMP/jeter.awk
BEGIN	{
	FS="\t";
	}
	{
	if(NR>1) printf(",");
	T = "bam";
	if(\$2 ~ /cram\$/) T="cram";
	printf("{");
	printf("\\"name\\":\\"%s\\",",\$1);
	printf("\\"format\\":\\"%s\\",",T);
	printf("\\"type\\":\\"alignment\\",");
	printf("\\"url\\":\\"%s\\",",\$2);
	printf("\\"showSoftClips\\": ${showSoftClips},");
	printf("\\"showInsertions\\": ${showInsertions}");
	printf("}\\n");
	}
EOF



samtools samples < TMP/jeter.list |\
	awk -f TMP/jeter.awk >> TMP/tracks.json

echo ']' >> TMP/tracks.json

# check json
python3 -m json.tool TMP/tracks.json 1>&2


create_report TMP/jeter.bed  "${fasta}" \\
	--ideogram "${cytoband}" \\
	--title "${meta.interval}" \\
	--flanking "${meta.flanking}" \\
	--roi TMP/jeter.bed \\
	${isBlank(info_columns)?"":"--info-columns \"${info_columns}\""} \\
	--track-config TMP/tracks.json  \\
	--output TMP/jeter.html

cat << '__EOF__' > TMP/jeter.xsl
<?xml version="1.0" encoding="UTF-8" ?>
<xsl:stylesheet xmlns:xsl="http://www.w3.org/1999/XSL/Transform" version="1.0">
  <xsl:output method="html" encoding="UTF-8"/>
  
  <xsl:template match="/">
    <xsl:apply-templates/>
  </xsl:template>

  <xsl:template match="title[name(..)='head']">
       <![CDATA[[${meta.title}]]>
  </xsl:template>
   
  <xsl:template match="body[name(..)='html']">
  <body>
  <div>
  m4_sinclude(TMP/header.html)m4_dnl
  </div>
  <xsl:apply-templates/>
  <div id="vcf2table">
  m4_sinclude(TMP/footer.html)m4_dnl
  </div>
  </body>
  </xsl:template>
  
  <xsl:template match="style[name(..)='head']">
        <xsl:copy>
          <xsl:copy-of select="@*"/>
          <xsl:apply-templates/>
          <xsl:text>
table.minimalistBlack { border: 1px solid #1F1F1F; text-align: left; border-collapse: collapse; }
table.minimalistBlack td, table.minimalistBlack th { border: 1px solid #1F1F1F; padding: 5px 2px; }
table.minimalistBlack tbody td { font-size: 13px; }
table.minimalistBlack thead { background: #CFCFCF; background: -moz-linear-gradient(top, #dbdbdb 0%, #d3d3d3 66%, #CFCFCF 100%);background: -webkit-l
inear-gradient(top, #dbdbdb 0%, #d3d3d3 66%, #CFCFCF 100%); background: linear-gradient(to bottom, #dbdbdb 0%, #d3d3d3 66%, #CFCFCF 100%); border-bot
tom: 2px solid #000000; }
table.minimalistBlack thead th { font-size: 15px; font-weight: bold; color: #000000; text-align: left; }
table.minimalistBlack tfoot td { font-size: 14px; } 
</xsl:text>
        </xsl:copy>
  </xsl:template>


  <xsl:template match="@*|node()">
        <xsl:copy>
          <xsl:copy-of select="@*"/>
          <xsl:apply-templates/>
        </xsl:copy>
  </xsl:template>

</xsl:stylesheet>
__EOF__



cat << EOF >  TMP/header.html
  <h1>${meta.interval}</h1>
  <div>${meta.title}</div>
  <div>${meta.description}</div>
EOF



if ${vcf?true:false}
then
	bcftools view --regions "${meta.contig}:${meta.start}-${meta.end}" -i 'POS=${meta.start}' "${vcf}" |\\
			${jvarkit} vcf2table \\
				${pedigree?"--pedigree \"${pedigree}\"":""} \\
				--format html \\
				--no-html-header  > TMP/footer.html
fi

cat << EOF >> TMP/footer.html
<div>
Generated on \$(date) by \${USER}.
</div>
EOF


xsltproc --html  TMP/jeter.xsl TMP/jeter.html | m4 -P > TMP/jeter2.html
mv TMP/jeter2.html ${prefix}.report.html

cat << EOF > ${prefix}.row.html
<tr>
	<td><a href="pages/${prefix}.report.html"><code>${meta.contig}:${meta.start}-${meta.end}</code></a></td>
	<td>${meta.title}</td>
	<td>${meta.description}</td>
</tr>
EOF


touch versions.yml
"""
stub:
def prefix = task.ext.prefix?:"${meta.id}"
"""
touch version "${prefix}.html"
"""
}


process ZIPIT {
tag "${meta.id}"
label "process_single"
input:
	tuple val(meta ),path("PAGES/*")
	tuple val(meta2),path("ROWS/*")
	tuple val(meta3),path("BAMS/*")
	tuple val(meta4),path("VCFS/*")
output:
	tuple val(meta),path("*.zip"),emit:zip
	path("versions.yml"),emit:versions
script:
	def prefix=task.ext.prefix?:"archive"
"""
mkdir -p archive/pages archive/bams archive/vcfs

cp -v BAMS/*.bam  archive/bams || true
cp -v VCFS/*.vcf.gz  VCFS/*.html VCF/*.txt archive/vcfs || true


cat << EOF > archive/index.html
<!DOCTYPE html>
<html><head><meta charset="UTF-8"><title>${prefix}: IGV reports</title></head>
<body>
<table>
 <thead>
	<tr><th>PAGE</th><th>title</th><th>Comment</th></tr>
 </thead>
 <tbody>
EOF

cp -vr PAGES/*.html archive/pages/

find ROWS/ -name "*.html" |\\
	LC_ALL=C sort -V |\\
	while read H
	do
		cat "\${H}" >> archive/index.html
	done



echo "</tbody></table></body></html>" >> archive/index.html

if ${prefix!="archive"}
then
	mv archive "${prefix}"
fi

zip -9r "${prefix}.zip" "${prefix}"
touch versions.yml
"""
}

process MAKE_MINIBAM {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	tuple val(meta1),path(fasta)
	tuple val(meta2),path(fai)
	tuple val(meta ),path(bam),path(bai)
	tuple val(meta3),val(beds)
output:
	tuple val(meta),path("*.bam"),emit:bam
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.minibam"
	def extend =  task.ext.extend?:150
"""
hostname 1>&2
mkdir -p TMP

cat << EOF > TMP/jeter.bed
${beds.join("\n")}
EOF


bedtools slop -b ${extend} -g ${fai} -i TMP/jeter.bed |\\
	sort -t '\t' -k1,1 -k2,2n   |\\
	bedtools merge > TMP/jeter2.bed

samtools view --reference ${fasta} --threads ${task.cpus} -L TMP/jeter2.bed -M -o TMP/jeter.bam "${bam}"

mv TMP/jeter.bam "${prefix}.bam"

touch versions.yml
"""
}


process MAKE_MINIVCF {
tag "${meta.id}"
label "process_single"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
afterScript "rm -rf TMP"
input:
	
	tuple val(meta ),path(vcf),path(tbi),val(beds)
output:
	tuple val(meta),path("*.vcf.gz"),emit:vcf
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.minivcf"
	def extend =  task.ext.extend?:10
"""
hostname 1>&2
mkdir -p TMP

cat << EOF > TMP/jeter.bed
${beds.join("\n")}
EOF


awk -F '\t' '{OFS="\t";B=int(\$2)-${extend};E=int(\$3)+${extend};if(B<0) B=0; printf("%s\t%d\t%d\\n",\$1,B,E);}' TMP/jeter.bed |\\
	sort -t '\t' -k1,1 -k2,2n   |\\
	bedtools merge > TMP/jeter2.bed

bcftools view --threads ${task.cpus} --regions-file TMP/jeter2.bed -O z9 -o TMP/jeter.vcf.gz "${vcf}"

mv TMP/jeter.vcf.gz "${prefix}.vcf.gz"

touch versions.yml
"""
}
