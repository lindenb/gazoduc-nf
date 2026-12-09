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
include { PREPARE_ONE_REFERENCE                   } from '../../subworkflows/samtools/prepare.one.ref2'
include { JENA_DOWNLOAD                           } from '../../modules/jena/download'
include { JENA_ARQ as JENA_ARQ_SO                 } from '../../modules/jena/arq'
include { TDB_LOADER                              } from '../../modules/jena/tdbloader'
include { TDB_QUERY as TDB_QUERY1                 } from '../../modules/jena/tdbquery'
include { TDB_QUERY as TDB_QUERY2                 } from '../../modules/jena/tdbquery'

include { GTF_TO_XML                              } from '../../modules/jvarkit/gtf2xml'
include { BED_TO_XML                              } from '../../modules/gazoduc-nf/jvarkit/bed2xml'
include { XSLTPROC as SPARQLSO2XSL                } from '../../modules/gazoduc-nf/xsltproc'
include { XSLTPROC as GENE2RDF_XSL                } from '../../modules/gazoduc-nf/xsltproc'
include { XSLTPROC as BED2RDF_XSL                 } from '../../modules/gazoduc-nf/xsltproc'
include { DOWNLOAD_GTF_OR_GFF3 as DOWNLOAD_GTF    } from '../../modules/gtf/download'
include { LINUX_SPLIT as LINUX_SPLIT_GTF          } from '../../modules/utils/linuxsplit'
include { isBlank                                 } from '../../modules/utils/functions.nf'
include { ECHO  as ECHO_SPARQL1                   } from '../../modules/utils/echo'
include { ECHO as ECHO_TRACKDB                    } from '../../modules/utils/echo'
include { ECHO as ECHO_TRACKHUB                   } from '../../modules/utils/echo'
include { ECHO as ECHO_TRACKGENOMES               } from '../../modules/utils/echo'
include { JENA_DESCENDANTS as DESCENDANTS1        } from '../../modules/jena/descendants'
include { TABIX_BED                               } from '../../modules/tabix/bed'
include { BED_TO_BIGBED                           } from '../../modules/ucsc/bed2bigbed'
include { DOWNLOAD_CHROM_INFO                     } from '../../modules/ucsc/download.chrominfo'
include { MULTIQC                                 } from '../../modules/multiqc'
include { COMPILE_VERSIONS                        } from '../../modules/versions/main.nf'


def XSD_NS() {
	return  "http://www.w3.org/2001/XMLSchema" ;
	}
def U1087_NS() {
	return  "https://umr1087.univ-nantes.fr/rdf/" ;
	}

workflow {
	metadata = [id:"knowledge"]
	versions = channel.empty()
	multiqc =  channel.empty()
	rdfdocs = channel.empty()

	if(params.fasta==null) {
		exit(-1,"--fasta missing")
		}
	if(params.accessions==null) {
		exit(-1,"--accessions missing")
		}
	
	PREPARE_ONE_REFERENCE(
			metadata.plus([
				with_scatter : true,
				with_complement:false,
				with_bed:false
				]),
			channel.fromPath(params.fasta).map{f->[[id:f.baseName],f]}
			)
	versions = versions.mix(PREPARE_ONE_REFERENCE.out.versions)

	JENA_DOWNLOAD(metadata)
	versions = versions.mix(JENA_DOWNLOAD.out.versions)
	
	DOWNLOAD_GTF(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(DOWNLOAD_GTF.out.versions)

	LINUX_SPLIT_GTF(DOWNLOAD_GTF.out.gtf.map{meta,gtf,_tbi->[meta,gtf]})
	versions = versions.mix(LINUX_SPLIT_GTF.out.versions)

	/*
	 * use scatter_bed to find places to cut gtf file
	 */
	ch1 = LINUX_SPLIT_GTF.out.output
		.map{_meta,f->(f instanceof List)?f:[f]}
		.flatMap()
		.map{gtf->[[id:gtf.name.md5()],gtf]}

	
	DOWNLOAD_ONTOLOGY(
		channel.of(
		[ [id:"hp"],"https://github.com/obophenotype/human-phenotype-ontology/raw/refs/heads/master/hp-base.owl"],
		[ [id:"doid"],"https://raw.githubusercontent.com/DiseaseOntology/HumanDiseaseOntology/main/src/ontology/doid.owl"],
		[ [id:"go"],"https://current.geneontology.org/ontology/go.owl"],
		[ [id:"mondo"] , "${params.mondo_url}"],
		[ [id:"bto"], "http://purl.obolibrary.org/obo/bto.owl" ],
		[ [id:"uberon"], "http://purl.obolibrary.org/obo/uberon.owl"],
		[ [id:"efo"], "http://www.ebi.ac.uk/efo/efo.owl"],
		[ [id:"oba"] , "http://purl.obolibrary.org/obo/oba.owl"],
		[ [id:"so"], "https://github.com/The-Sequence-Ontology/SO-Ontologies/raw/refs/heads/master/Ontology_Files/so-simple.owl"]
		).filter{meta,_url->isBlank(params.ontologies_regex) || meta.id.matches("${params.ontologies_regex}")}
		)
	versions = versions.mix(DOWNLOAD_ONTOLOGY.out.versions)
	rdfdocs = rdfdocs.mix(DOWNLOAD_ONTOLOGY.out.rdf)

	rdfdocs = rdfdocs.mix(channel.of([[id:"custom"],file("${moduleDir}/assets/custom.rdf")]))


	/** convert GTF to XML */
	GTF_TO_XML(
		PREPARE_ONE_REFERENCE.out.dict ,
		ch1.map{meta,gtf->[meta,gtf,[]]}
		)
	versions = versions.mix(GTF_TO_XML.out.versions)


	/** we're going to convert the gtf biotype to a new XSLT stylesheet to convert biotypes to URI 
	  first we query Sequence Ontology for all Classes
	
	*/
	
	JENA_ARQ_SO(
		JENA_DOWNLOAD.out.arq,
		DOWNLOAD_ONTOLOGY.out.rdf.filter{meta,_rdf->meta.id=="so"},
		[[id:"q",sparql_query: """
			prefix owl: <http://www.w3.org/2002/07/owl#>
			prefix rdfs: <http://www.w3.org/2000/01/rdf-schema#>

			SELECT DISTINCT ?url ?label
			WHERE
			{
				?url a owl:Class .
				?url rdfs:label ?label .
			}
			"""
			],[]]
		)
	versions = versions.mix(JENA_ARQ_SO.out.versions)
	
	/* convert the sparql XML output to a XSLT stylesheet */
	SPARQLSO2XSL(
		[[id:"rec.biotype"],file("${moduleDir}/assets/sparql.so2xsl.xsl")],
		JENA_ARQ_SO.out.output
		)
	versions = versions.mix(SPARQLSO2XSL.out.versions)
	

	// now we have the stylesheet, combine both stylesheet and convert RDF
	GENE2RDF_XSL(
		SPARQLSO2XSL.out.xml.map{meta,xsl->[meta,[file("${moduleDir}/assets/gtf2rdf.xsl"),file("${moduleDir}/assets/dict2rdf.xsl"),xsl]]}.first(),
		GTF_TO_XML.out.xml
		)
	versions = versions.mix(GENE2RDF_XSL.out.versions)
	rdfdocs = rdfdocs.mix(GENE2RDF_XSL.out.xml)

// https://github.com/monarch-initiative/mondo/blob/master/src/sparql/reports/disease-gene-associations.sparql


	DOWNLOAD_GOA([id:"goa"])
	versions = versions.mix(DOWNLOAD_GOA.out.versions)
	rdfdocs = rdfdocs.mix(DOWNLOAD_GOA.out.rdf)


	DOWNLOAD_NCBI_INFO([id:"ncbi"])
	versions = versions.mix(DOWNLOAD_NCBI_INFO.out.versions)
	rdfdocs = rdfdocs.mix(DOWNLOAD_NCBI_INFO.out.rdf)


	DOWNLOAD_STRING([id:"stringdb"])
	versions = versions.mix(DOWNLOAD_STRING.out.versions)
	rdfdocs = rdfdocs.mix(DOWNLOAD_STRING.out.rdf)

	GWAS_CATALOG([id:"gwascatalog"])
	versions = versions.mix(GWAS_CATALOG.out.versions)
	rdfdocs = rdfdocs.mix(GWAS_CATALOG.out.rdf)
	
	DOWNLOAD_MONARCH([id:"monarch"])
	versions = versions.mix(DOWNLOAD_MONARCH.out.versions)
	rdfdocs = rdfdocs.mix(DOWNLOAD_MONARCH.out.rdf)

	if(params.bed!=null) {
		BED_TO_XML(
			PREPARE_ONE_REFERENCE.out.dict,
			[[id:"${params.bed.md5()}"],file(params.bed)]
			)
		versions = versions.mix(BED_TO_XML.out.versions)

		BED2RDF_XSL(
			[[id:"bed2xml"],[file("${moduleDir}/assets/bedxml2rdf.xsl"),file("${moduleDir}/assets/dict2rdf.xsl")]],
			BED_TO_XML.out.xml
			)
		rdfdocs = rdfdocs.mix(BED2RDF_XSL.out.xml)
		}



	TDB_LOADER(
		JENA_DOWNLOAD.out.tdbloader, 
		rdfdocs.map{_meta,f->f}.collect().map{f->[[id:"rdfs"],f.sort()]} 
		)
	versions = versions.mix(TDB_LOADER.out.versions)

	datadir_ch = TDB_LOADER.out.datadir

	terms_ch = [[id:"terms"],file("${params.accessions}")]
	
	

	DESCENDANTS1(
		JENA_DOWNLOAD.out.tdbquery, 
		datadir_ch,
		(params.exclude_accessions==null?
			([[id:"noexclude"],[]]):
			([[id:"exclude"],file("${params.exclude_accessions}")])
			),
		terms_ch
		)
	
	PREPARE_QUERY(
		DESCENDANTS1.out.children,
		channel.of(
			[[id:"gwascat"],file("${moduleDir}/assets/gwascat.01.sparql")],
			[[id:"mondo"],  file("${moduleDir}/assets/mondo.01.sparql")]
			)
		)

	/*
	BUILD_MONDO_QUERY(
		DESCENDANTS1.out.children,
		[[id:"chunck"],file("${moduleDir}/assets/mondo.01.sparql.m4")]
		)*/
	datadir_ch = datadir_ch.combine(PREPARE_QUERY.out.sparql.count()).map{m,f,_c->[m,f]}.first()


	TDB_QUERY1(
		JENA_DOWNLOAD.out.tdbquery, 
		datadir_ch,
		PREPARE_QUERY.out.sparql
		)
	versions = versions.mix(TDB_QUERY1.out.versions)
		

	PREPARE_STRINGDB_QUERY(
		TDB_QUERY1.out.output.filter{meta,_f->meta.id=="mondo"},
		[[id:"stringdb"],file("${moduleDir}/assets/stringdb.01.sparql")],	
	)

	datadir_ch = datadir_ch.combine(TDB_QUERY1.out.output.count()).map{m,f,_c->[m,f]}.first()

	TDB_QUERY2(
		JENA_DOWNLOAD.out.tdbquery, 
		datadir_ch,
		PREPARE_STRINGDB_QUERY.out.sparql
		)

	SIMPLIFY_STRINGDB(
		TDB_QUERY2.out.output
		)
	simplified_stringdb = SIMPLIFY_STRINGDB.out.bed.map{meta,f->[meta.plus(id:"stringdb2"),f]}


	datadir_ch = datadir_ch.combine(TDB_QUERY2.out.output.count()).map{m,f,_c->[m,f]}.first()
	MAKE_EXECUTABLE(
		JENA_DOWNLOAD.out.tdbquery, 
		datadir_ch
		)

	TABIX_BED(TDB_QUERY1.out.output.mix(TDB_QUERY2.out.output).mix(simplified_stringdb))
	versions = versions.mix(TABIX_BED.out.versions)


	
	
	dispatch_ch1 = TDB_QUERY2.out.output
		.mix(TDB_QUERY1.out.output)
		.mix(simplified_stringdb)
		.join(channel.of(
			[[id:"stringdb" ] ,file("${moduleDir}/assets/stringdb.as"),  ["type":"bed4+9"]],
			[[id:"gwascat"  ], file("${moduleDir}/assets/gwascat.as"),   ["type":"bed4+4"]],
			[[id:"mondo"    ], file("${moduleDir}/assets/mondo.as"),     ["type":"bed4+7"]],
			[[id:"stringdb2"], file("${moduleDir}/assets/stringdb2.as"), ["type":"bed4+5"]],
			))
		.multiMap{meta1,bed,schema,meta2->
			ch_bed: [meta1.plus(meta2),bed]
			ch_as : [meta1.plus(meta2),schema]
			}

	/** convert to bigbed */
	DOWNLOAD_CHROM_INFO(PREPARE_ONE_REFERENCE.out.dict)
	versions = versions.mix(DOWNLOAD_CHROM_INFO.out.versions)

	BED_TO_BIGBED(
		dispatch_ch1.ch_bed,
		dispatch_ch1.ch_as,
		DOWNLOAD_CHROM_INFO.out.chromInfo,
		)
	versions = versions.mix(BED_TO_BIGBED.out.versions)

	ECHO_TRACKDB(
		BED_TO_BIGBED.out.bigBed.map{meta,bb->"""
			track ${meta.id}
			bigDataUrl ${bb.name}
			shortLabel ${bb.name}
			longLabel ${bb.name}
			type bigBed

			"""}
		.map{s->s.replaceAll("\n\\s+", "\n")}
		.collect()
		.map{array->array.join("\n\n")}
		.combine(DOWNLOAD_CHROM_INFO.out.chromInfo)
		.map{text,meta,_f->meta.plus([message:text,here_document:true])}
		)

	ECHO_TRACKHUB([
		id:"trackhub",
		here_document: true,
		message:"""
hub ${params.prefix}knowledgeBase
shortLabel ${params.prefix}knowledgeBase
longLabel ${params.prefix}knowledgeBase
genomesFile genomes.txt
email me@nowhere.com
			"""
		])
	ECHO_TRACKGENOMES(
		DOWNLOAD_CHROM_INFO.out.chromInfo.map{meta,_f->
		"""
		genome ${meta.ucsc_name}
		trackDb ${meta.ucsc_name}/trackDb.txt
		"""
		}
		.map{s->s.replaceAll("\n\\s+", "\n")}
		.map{s->[id:"genomes",message:s,here_document:true]}
	)

	README(
		terms_ch,
		DESCENDANTS1.out.children,
		TDB_QUERY1.out.output.filter{meta,_f->meta.id=="mondo"}
		)


	COMPILE_VERSIONS(versions.collect())
    multiqc = multiqc.mix(COMPILE_VERSIONS.out.multiqc)
	
    MULTIQC(
		[[id:"no_mqc_config"],[]],
        multiqc.collect().map{f->[metadata,f]}
		)
	}


process DOWNLOAD_NCBI_INFO {
label "process_single"
input:
        val(meta)
output:
        tuple val(meta),path("*.gz"),emit:rdf
		path("versions.yml"),emit:versions
script:
	def url = task.ext.url?:"https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
"""
mkdir -p TMP

cat << 'EOF' > TMP/jeter.awk
(NR>1) {
	N=split(\$6,a,/[|]/);
	for(i=1;i<=N;i++) {
		if(a[i] ~ /^Ensembl\\:/) {
			printf("<u:Gene rdf:about=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\">\\n", substr(a[i],9) );
				printf("  <u:ncbi_gene_id>%s</u:ncbi_gene_id>\\n",\$2);
				printf("  <u:description><![CDATA[%s]]></u:description>\\n",\$12);

			for(j=1;j<=N;j++) {
				if(i==j) continue;
				if(a[j] ~ /^MIM\\:/) {
					printf("  <u:omim>%s</u:omim>\\n",substr(a[j],5));
					}
				else if(a[j] ~ /^HGNC\\:/) {
					printf("  <u:hgnc>%s</u:hgnc>\\n",substr(a[j],6));
					}
				}
			printf("</u:Gene>\\n");
			break;
			}
		}
	}
EOF

cat << EOF > TMP/ncbi.rdf
<?xml version="1.0" encoding="UTF-8" ?>
<rdf:RDF
        xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
        xmlns:dc="http://purl.org/dc/elements/1.1/"
        xmlns:u="${U1087_NS()}"
  >
EOF

curl -L "${url}" |\\
	gunzip -c |\\
	awk -F '\t' -f TMP/jeter.awk >> TMP/ncbi.rdf

echo '</rdf:RDF>' >> TMP/ncbi.rdf
gzip TMP/ncbi.rdf


mv TMP/ncbi.rdf.gz ./

echo << EOF > versions.yml
${task.process}:
	ncbi_gene_info: ${url}
EOF
"""

stub:
"""
touch ncbi.rdf versions.yml
gzip ncbi.rdf
"""
}
/*

>>> 9
$1              Gene : ENSG00000000003
$2         Gene name : TSPAN6
$3            Tissue : Breast
$4   IHC tissue name : Breast
$5         Cell type : myoepithelial cells
$6             Level : Not detected
$7       Reliability : Approved
<<< 9

*/
process PROTEIN_ATLAS {
afterScript "rm -rf TMP"
input:
	val(meta)
output:
        tuple val(meta),path("*.gz"),emit:rdf
script:
	def url = "https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip"
"""
mkdir -p TMP


cat << EOF > TMP/atlas.rdf
<?xml version="1.0" encoding="UTF-8" ?>
<rdf:RDF
        xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
        xmlns:dc="http://purl.org/dc/elements/1.1/"
        xmlns:u="${U1087_NS()}"
  >
EOF


cat << EOF | tr ":" "_" | tr "|" "\t" | sort -T TMP -t '\t' -k1,1 > TMP/jeter.a
Adipose tissue|UBERON:0001013
Brown adipose tissue|UBERON:0001013
Adrenal gland|UBERON:0002369
Appendix|UBERON:0013689
Bone marrow|UBERON:0002371
Breast|UBERON:0000310
Breast|UBERON:0001911
Bronchus|UBERON:0002185
Caudate|UBERON:0001873
Cartilage|UBERON:0002418
Cerebellum|UBERON:0002037
Cerebral cortex|UBERON:0000956
Cervix|UBERON:0000002
Choroid plexus|UBERON:0001886
Colon|UBERON:0001155
Duodenum|UBERON:0002114
Endometrium|UBERON:0001295
Epididymis|UBERON:0001301
Esophagus|UBERON:0001043
Fallopian tube|UBERON:0003889
Gallbladder|UBERON:0002110
Heart muscle|UBERON:0000948
Heart muscle|UBERON:0001133
Hippocampus|UBERON:0002305
Hypothalamus|UBERON:0001898
Dorsal raphe|UBERON:0002043
Efferent ducts|UBERON:0006946
Eye|UBERON:0000970
Hair|UBERON:0000329
Kidney|UBERON:0002113
Liver|UBERON:0002107
Lung|UBERON:0002048
Lactating breast|UBERON:0001911
Lymph node|UBERON:0000029
Nasopharynx|UBERON:0001728
Oral mucosa|UBERON:0003343
Ovary|UBERON:0000992
Pancreas|UBERON:0001264
Parathyroid gland|UBERON:0001132
Placenta|UBERON:0001987
Pituitary gland|UBERON:0000007
Prostate|UBERON:0002367
Retina|UBERON:0000966
Rectum|UBERON:0001052
Salivary gland|UBERON:0001044
Seminal vesicle|UBERON:0000998
Skeletal muscle|UBERON:0001134
Skin|UBERON:0000014
Skin|UBERON:0001003
Skin|UBERON:0000014
Small intestine|UBERON:0002108
Smooth muscle|UBERON:0001135
Soft tissue|UBERON:0003104
Sole of foot|UBERON:0008338
Spleen|UBERON:0002106
Stomach|UBERON:0000945
Testis|UBERON:0000473
Thyroid gland|UBERON:0002046
Thymus|UBERON:0002370
Tonsil|UBERON:0002372
Urinary bladder|UBERON:0001255
Substantia nigra|UBERON:0002038
Vagina|UBERON:0000996
N/A|N/A
EOF

curl -o TMP/jeter.zip "${url}" 

unzip -p  TMP/jeter.zip  normal_ihc_data.tsv |\\
	tail -n +2 |\\
	sort -T TMP -t '\t' -k3,3 > TMP/jeter.b


join -t '\t' -1 1 -2 3 -v 2 TMP/jeter.a TMP/jeter.b | head > TMP/jeter.c
cat TMP/jeter.c
test ! -s TMP/jeter.c

join -t '\t' -1 1 -2 3 -o '1.2,2.1,2.6,2.7'  TMP/jeter.a TMP/jeter.b |\\
	awk -F '\t' '{
		if(\$1=="N/A") next;
		printf("<u:ProteinAtlasIHC>");
		printf("<u:has_tissue rdf:resource=\\"http://purl.obolibrary.org/obo/%s\\"/>",\$1);
		printf("<u:has_gene rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\"/>",\$2);
		printf("<u:level>%s</u:level>",\$3);
		printf("</u:ProteinAtlasIHC>\\n");
		}' >> TMP/atlas.rdf


echo '</rdf:RDF>' >> TMP/atlas.rdf

gzip TMP/atlas.rdf
mv  TMP/atlas.rdf.gz ./
"""
}


process DOWNLOAD_STRING {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
input:
	val(meta)
output:
        tuple val(meta),path("*.gz"),emit:rdf
		path("versions.yml"),emit:versions
script:
	def url = "https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz"
	def treshold  = task.ext.treshold?:900
"""
mkdir -p TMP

cat << EOF > TMP/string.rdf
<?xml version="1.0" encoding="UTF-8" ?>
<rdf:RDF
        xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
        xmlns:dc="http://purl.org/dc/elements/1.1/"
		xmlns:owl ="http://www.w3.org/2002/07/owl#"
        xmlns:u="${U1087_NS()}"
  >

 <owl:Class rdf:about="${U1087_NS()}StringInteraction">
		<rdfs:label>string_interaction</rdfs:label>
		<rdfs:comment>Interaction in String Database ${url}</rdfs:comment>
 </owl:Class>
EOF

curl "${url}" |\\
	gunzip -c |\\
	awk  '(\$3 > ${treshold} && \$1!=\$2) {
		gsub(/^9606\\./,"",\$1);
		gsub(/^9606\\./,"",\$2); 
		printf("<u:StringInteraction>\\n");
			printf("  <u:protein_1 rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\"/>\\n",\$1);
			printf("  <u:protein_2 rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\"/>\\n",\$2);
			printf("  <u:treshold  rdf:datatype=\\"${XSD_NS()}#double\\">%s</u:treshold>\\n",\$3);
		printf("</u:StringInteraction>\\n");
	}' >> TMP/string.rdf

echo '</rdf:RDF>' >> TMP/string.rdf

gzip --best TMP/string.rdf
mv TMP/string.rdf.gz ./

cat << EOF > versions.yml
${task.process}:
	string: ${url}
EOF
"""
stub:
"""
touch string.rdf versions.yml
gzip string.rdf
"""
}


process DOWNLOAD_MONARCH {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
input:
	val(meta)
output:
        tuple val(meta),path("*.rdf.gz"),emit:rdf
		path("versions.yml"),emit:versions
script:
	def base=task.ext.base?:"https://data.monarchinitiative.org/monarch-kg/latest/tsv/all_associations"
"""
mkdir -p TMP
cat << EOF > TMP/monarch.rdf
<?xml version="1.0" encoding="UTF-8" ?>
<rdf:RDF
        xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
        xmlns:dc="http://purl.org/dc/elements/1.1/"
		xmlns:owl ="http://www.w3.org/2002/07/owl#"
		xmlns:biolink = "https://w3id.org/biolink/vocab/"
        xmlns:u="${U1087_NS()}"
  >
    <owl:Class rdf:about="https://w3id.org/biolink/vocab/related_to">
	<rdfs:label>related to</rdfs:label>
    </owl:Class>


    <owl:Class rdf:about="https://w3id.org/biolink/vocab/gene_associated_with_condition">
        <rdfs:label>gene associated with condition</rdfs:label>
         <rdfs:subClassOf rdf:resource="https://w3id.org/biolink/vocab/related_to"/>
    </owl:Class>

    <owl:Class rdf:about="https://w3id.org/biolink/vocab/contributes_to">
        <rdfs:label>contributes_to</rdfs:label>
         <rdfs:subClassOf rdf:resource="https://w3id.org/biolink/vocab/related_to"/>
    </owl:Class>

    <owl:Class rdf:about="https://w3id.org/biolink/vocab/causes">
        <rdfs:label>causes</rdfs:label>
	 <rdfs:subClassOf rdf:resource="https://w3id.org/biolink/vocab/related_to"/>
    </owl:Class>

    <owl:Class rdf:about="https://w3id.org/biolink/vocab/associated_with_increased_likelihood_of">
        <rdfs:label>associated with increased likelihood of</rdfs:label>
	 <rdfs:subClassOf rdf:resource="https://w3id.org/biolink/vocab/related_to"/>
    </owl:Class>

EOF

for U in  "${base}/correlated_gene_to_disease_association.all.tsv.gz"  "${base}/causal_gene_to_disease_association.all.tsv.gz"
do

	curl -L  "\${U}" |\\
		gunzip -c |\\
		awk -F '\t' '(NR>1 && \$3=="biolink:Gene" && \$4=="NCBITaxon:9606" && \$8 ~ /^MONDO:/) {
		relation = "https://w3id.org/biolink/vocab/gene_associated_with_condition";
		gsub(/^biolink:/,"",\$7);
		printf("<u:Monarch>\\n");
		printf("  <u:gene_name>%s</u:gene_name>\\n",\$2);
		printf("  <u:gene_disease_relation rdf:resource=\\"https://w3id.org/biolink/vocab/%s\\"/>\\n",\$7);
		printf("  <u:disease rdf:resource=\\"http://purl.obolibrary.org/obo/MONDO_%s\\"/>\\n",substr(\$8,7));
		printf("</u:Monarch>\\n");
		}'>> TMP/monarch.rdf

done

echo '</rdf:RDF>' >> TMP/monarch.rdf
gzip --best TMP/monarch.rdf

mv TMP/monarch.rdf.gz ./

cat << EOF > versions.yml
${task.process}:
	base: ${base}
EOF

"""
}


process DOWNLOAD_GOA {
label "process_single"
input:
	val(meta)
output:
        tuple val(meta),path("*.gz"),emit:rdf
		path("versions.yml"),emit:versions
script:
	def url=task.ext.url?:"https://current.geneontology.org/annotations/goa_human.gaf.gz"
"""
mkdir -p TMP

cat << EOF > TMP/goa.rdf
<?xml version="1.0" encoding="UTF-8" ?>
<rdf:RDF
        xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
        xmlns:dc="http://purl.org/dc/elements/1.1/"
		xmlns:owl ="http://www.w3.org/2002/07/owl#"
        xmlns:u="${U1087_NS()}"
  >

 <owl:Class rdf:about="${U1087_NS()}GOAEvidence">
		<rdfs:label>goa_evidence</rdfs:label>
		<rdfs:comment>Evidence in GOA (like 'Inferred by Curator')</rdfs:comment>
 </owl:Class>
 
 <owl:Class rdf:about="${U1087_NS()}GOAQualifier">
		<rdfs:label>goa_qualifier</rdfs:label>
 </owl:Class> 

 <owl:Class rdf:about="${U1087_NS()}GOAEntry">
		<rdfs:label>goa_entry</rdfs:label>
		<rdfs:comment>entry in goa (${url})</rdfs:comment>
 </owl:Class> 
 
EOF

cat << EOF | awk -F '|' '{printf("<u:GOAEvidence rdf:about=\\"${U1087_NS()}goa/evidence/%s\\"><dc:title>%s</dc:title><u:weight rdf:datatype=\\"${XSD_NS()}#int\\">%d</u:weight></u:GOAEvidence>\\n",\$1,\$2,(NR<3 || \$3==""?0:int(\$3)));}'  >> TMP/goa.rdf
IC|Inferred by Curator 
IBA|Inferred from Biological aspect of Ancestor 
IBD|Inferred from Biological aspect of Descendant 
IDA|Inferred from Direct Assay 
IEA|Inferred from Electronic Annotation 
EXP|Inferred from Experiment 
IEP|Inferred from Expression Pattern 
IGI|Inferred from Genetic Interaction 
IGC|Inferred from Genomic Context 
HDA|Inferred from High Throughput Direct Assay 
HTP|Inferred from High Throughput Experiment 
HEP|Inferred from High Throughput Expression Pattern 
HGI|Inferred from High Throughput Genetic Interaction 
HMP|Inferred from High Throughput Mutant Phenotype 
IKR|Inferred from Key Residues 
IMP|Inferred from Mutant Phenotype 
IPI|Inferred from Physical Interaction 
IRD|Inferred from Rapid Divergence
RCA|Inferred from Reviewed Computational Analysis 
ISA|Inferred from Sequence Alignment 
ISM|Inferred from Sequence Model 
ISS|Inferred from Sequence or structural Similarity 
ISO|Inferred from Sequence Orthology 
ND|No biological Data available 
NAS|Non-traceable Author Statement 
TAS|Traceable Author Statement 
EOF


echo 'acts_upstream_of,acts_upstream_of_negative_effect,acts_upstream_of_or_within,acts_upstream_of_or_within_negative_effect,acts_upstream_of_or_within_positive_effect,acts_upstream_of_positive_effect,colocalizes_with,contributes_to,enables,involved_in,is_active_in,located_in,part_of' |\
	 tr "," "\\n" |\\
	 awk  '{W=0; printf("<u:GOAQualifier rdf:about=\\"${U1087_NS()}goa/qualifier/%s\\"><dc:title>%s</dc:title><u:weight rdf:datatype=\\"${XSD_NS()}#int\\">%s</u:weight></u:GOAQualifier>\\n",\$1,\$1,int(W));}'  >> TMP/goa.rdf

cat << 'EOF' > TMP/jeter.awk
/^!/ {next;}
(\$4 ~ /^NOT/) {next;}
(\$13!="taxon:9606") {next;}

	{
	G=\$5;
	gsub(/:/,"_",G);
	printf("<u:GOAEntry>\\n");
	  printf("  <u:gene_name>%s</u:gene_name>\\n",\$3);
	  printf("  <u:has_go rdf:resource=\\"http://purl.obolibrary.org/obo/%s\\"/>\\n",G);
	  printf("  <u:has_qualifier rdf:resource=\\"${U1087_NS()}goa/qualifier/%s\\"/>\\n",\$4);
	  printf("  <u:has_evidence rdf:resource=\\"${U1087_NS()}goa/evidence/%s\\"/>\\n",\$7);

	N=split(\$6,a,/[|]/);
	for(i=1;i<=N;i++) {
		if(a[i] ~ /^PMID\\:/) {
			printf("  <u:has_reference rdf:resource=\\"https://pubmed.ncbi.nlm.nih.gov/%s\\"/>",substr(a[i],6));
			}
		}  
	printf("</u:GOAEntry>\\n");
	}

EOF

curl -L "${url}" | gunzip -c |awk -F '\t' -f TMP/jeter.awk >> TMP/goa.rdf


echo '</rdf:RDF>' >> TMP/goa.rdf
gzip --best TMP/goa.rdf

mv TMP/goa.rdf.gz ./

cat << EOF > versions.yml
${task.process}:
	goa: ${url}
EOF
"""
stub:
"""
touch goa.rdf versions.yml
gzip goa.rdf
"""
}

process DOWNLOAD_ONTOLOGY {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta),val(u)
output:
	tuple val(meta),path("*.gz"),emit:rdf
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}"
"""
mkdir -p TMP
curl -L -o TMP/jeter.rdf "${u}"
gzip TMP/jeter.rdf
mv TMP/jeter.rdf.gz "${prefix}.rdf.gz"
rmdir TMP

cat << EOF > versions.yml
"${task.process}":
	url: ${u}
EOF
"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml "${prefix}.rdf.gz"
"""
}

process GWAS_CATALOG {
label "process_single"
tag "${meta.id}"
afterScript "rm -rf TMP"
input:
	val(meta)
output:
	 tuple val(meta),path("*.gz"),emit:rdf
	 path("versions.yml"),emit:versions
script:
	def url=task.ext.url?:"https://www.ebi.ac.uk/gwas/api/search/downloads/associations/v1.0.2?split=false"
	def prefix = task.ext.prefix?:"${meta.id}"
"""
mkdir -p TMP
set -x
cat << 'EOF' > TMP/jeter.awk
	{
	if(\$37=="") next;
	gsub(/[^A-Za-z, 0-9\\-;]+/,"_",\$16);
	gsub(/[^A-Za-z, 0-9\\-;]+/,"_",\$17);
	gsub(/[^A-Za-z, 0-9\\-;]+/,"_",\$18);
	gsub(/\\.[0-9]+\$/,"",\$4);
	printf("<u:GWASCatalogEntry>\\n");
	if(\$16!="" && \$17!="") {
		gsub(/[ ]/,"",\$16);
		N=split(\$16,a,/[,]/);
		for(i=1;i<=N;i++) printf("  <u:upstream_gene  rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\"/>\\n",a[i]);
		gsub(/[ ]/,"",\$17);
		N=split(\$17,a,/[,]/);
		for(i=1;i<=N;i++) printf("  <u:downstream_gene  rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\"/>\\n",a[i]);
		}
	else
		{
		gsub(/[ ]/,"",\$18);
		N=split(\$18,a,/[,]/);
		for(i=1;i<=N;i++) {
			printf("  <u:upstream_gene  rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\"/>\\n",a[i]);
			printf("  <u:downstream_gene  rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\"/>\\n",a[i]);
			}
		}
	printf("  <u:p-value  rdf:datatype=\\"${XSD_NS()}#double\\">%s</u:p-value>\\n",\$28);
	printf("  <u:study>\\n");
		printf("    <u:GWASCatalogStudy  rdf:about=\\"https://www.ebi.ac.uk/gwas/studies/%s\\">\\n",\$37);
		printf("    <dc:title><![CDATA[%s]]></dc:title>\\n",\$7);
		gsub(/[ ]/,"",\$36);
		N=split(\$36,a,/[,]/);
		for(i=1;i<=N;i++) printf("    <u:mappedTrait rdf:resource=\\"%s\\"/>\\n",a[i]);
		printf("    </u:GWASCatalogStudy>\\n");
	printf("  </u:study>\\n");
	printf("</u:GWASCatalogEntry>\\n");
	}

EOF

cat << EOF > TMP/${prefix}.rdf
<?xml version="1.0" encoding="UTF-8" ?>
<rdf:RDF
        xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
        xmlns:dc="http://purl.org/dc/elements/1.1/"
		xmlns:owl ="http://www.w3.org/2002/07/owl#"
        xmlns:u="${U1087_NS()}"
  >

 <owl:Class rdf:about="${U1087_NS()}GWASCatalogEntry">
		<rdfs:label>gwas_catalog_entry</rdfs:label>
		<rdfs:comment>Entry in gwas catalog (${url})</rdfs:comment>
 </owl:Class> 

 <owl:Class rdf:about="${U1087_NS()}GWASCatalogStudy">
		<rdfs:label>gwas_catalog_study</rdfs:label>
		<rdfs:comment>study in gwas catalog (${url})</rdfs:comment>
 </owl:Class> 

EOF

curl -L -o TMP/jeter.zip "${url}"

unzip -p TMP/jeter.zip gwas-catalog-download-associations-alt-full.tsv |\\
	tail -n +2 |\
	awk -F '\t' -f TMP/jeter.awk  >> TMP/${prefix}.rdf

echo "</rdf:RDF>" >> TMP/${prefix}.rdf
gzip TMP/${prefix}.rdf
mv TMP/${prefix}.rdf.gz ./

cat << EOF > versions.yml
"${task.process}":
	url: ${url}
EOF
"""
stub:
	def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml "${prefix}.rdf.gz"
"""
}



process PREPARE_QUERY {
tag "${meta.id}"
input:
	tuple val(meta1 ),path(terms)
	tuple val(meta ),path("template.sparql.txt")
output:
	tuple val(meta),path("*.sparql"),emit:sparql
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.query"
"""
mkdir -p TMP
awk -F '\t' '(\$1!="uri") {printf("<%s>\\n", \$1);}' "${terms}" > TMP/terms.txt

sed '/__TERMS__/{
	r TMP/terms.txt
	d
	}' template.sparql.txt > ${prefix}.sparql

rm TMP/terms.txt
touch versions.yml
"""
}

process PREPARE_STRINGDB_QUERY {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta1 ),path(table)
	tuple val(meta ),path("template.sparql.txt")
output:
	tuple val(meta),path("*.sparql"),emit:sparql
	tuple val(meta),path("genes.txt"),emit:genes
	path("versions.yml"),emit:versions
script:
	def prefix = task.ext.prefix?:"${meta.id}.query"
"""
mkdir -p TMP

cut -f 5 "${table}" | sort -T TMP | uniq > genes.txt

awk -F '\t'  '{printf("<http://rdf.ebi.ac.uk/resource/ensembl/%s>\\n", \$0);}' genes.txt  > TMP/ids.txt

sed '/__GENE_ID__/{
	r TMP/ids.txt
	d
	}' template.sparql.txt > ${prefix}.sparql

rm TMP/ids.txt
touch versions.yml
"""
}



process MAKE_EXECUTABLE {
tag "${meta.id}"
input:
	tuple val(meta1 ),path(tdbquery_exe)
	tuple val(meta ),path(datadir)
output:
	tuple val(meta),path("*.arq.sh"),emit:executable
script:
	def prefix=task.ext.prefix?:"${meta.id}"
"""
cat << 'EOF' > jeter.arq.txt
#!/bin/bash
set -e
${tdbquery_exe.toRealPath()} \\
    --loc '${datadir.toRealPath()}' \\
    --results=TSV \\
    --query=\${1} 
EOF

chmod +x jeter.arq.txt
mv jeter.arq.txt "${prefix}.arq.sh"
"""
}

process SIMPLIFY_STRINGDB {
tag "${meta.id}"
conda "${moduleDir}/../../conda/bioinfo.01.yml"
input:
	tuple val(meta ),path(bed)
output:
	tuple val(meta),path("*.datamash.bed"),emit:bed
	path("versions.yml"),emit:versions
script:
"""
sort -T . -t '\t' -k1,1 -k2,2 -k3,3 -k5,5 "${bed}" |\\
	datamash --group 1,2,3,5 first 4  first 6 unique 11 unique 10 unique 12|\\
	awk -F '\t' '{printf("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\\n",\$1,\$2,\$3,\$5,\$4,\$6,\$7,\$8,\$9);}' |\\
	sort  -T .  -t '\t' -k1,1 -k2,2n > ${meta.id}.datamash.bed

touch versions.yml
"""
}

process README {
tag "${meta.id}"
input:
	tuple val(meta1 ),path(accessions)
	tuple val(meta2 ),path(children)
	tuple val(meta  ),path(mondo)
output:
	tuple val(meta),path("README.md"),emit:readme
script:
"""

cat << 'EOF' > jeter.txt

# ${params.prefix?:""}

## OUTPUT

  - **mondo** is a BED extracted using the gene/disease assocuiation
  - **gwascat** is a BED extracted using the gwas catalog and the disease associated to the association test.
  - **strindb** is a BED of the proteins found in **stringdb** associated/linked/interacting to the genes in the **mondo** output.

## INPUT URIS

```
EOF

grep -v "^#" "${accessions}"  >> jeter.txt

cat << 'EOF' >> jeter.txt
 ```

## COMPUTED TERMS 

| uri | label |
|-----|-------|
EOF


awk -F '\t' '(\$1!="uri") {printf("| [%s](%s) | %s |\\n",\$1,\$1,\$2);}' "${children}"  >> jeter.txt


cat << 'EOF' >> jeter.txt

---

WorkDir : `${workflow.workDir}`
EOF

echo -n "Date : " >> jeter.txt
date >> jeter.txt

mv jeter.txt README.md
"""
}
