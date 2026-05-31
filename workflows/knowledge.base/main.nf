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
include { PREPARE_ONE_REFERENCE                   } from '../../subworkflows/samtools/prepare.one.ref'
include { JENA_DOWNLOAD                           } from '../../modules/jena/download'
include { JENA_ARQ as JENA_ARQ_SO                 } from '../../modules/jena/arq'
include { TDB_LOADER                              } from '../../modules/jena/tdbloader'
include { TDB_QUERY as TDB_QUERY1                 } from '../../modules/jena/tdbquery'
include { TDB_QUERY as TDB_QUERY2                 } from '../../modules/jena/tdbquery'

include { GTF_TO_XML                              } from '../../modules/jvarkit/gtf2xml'
include { BED_TO_XML                              } from '../../modules/jvarkit/bed2xml'
include { XSLTPROC as SPARQLSO2XSL                } from '../../modules/xsltproc'
include { XSLTPROC as GENE2RDF_XSL                } from '../../modules/xsltproc'
include { XSLTPROC as BED2RDF_XSL                 } from '../../modules/xsltproc'
include { DOWNLOAD_GTF_OR_GFF3 as DOWNLOAD_GTF    } from '../../modules/gtf/download'
include { LINUX_SPLIT as LINUX_SPLIT_GTF          } from '../../modules/utils/linuxsplit'
include { isBlank                                 } from '../../modules/utils/functions.nf'
include { ECHO  as ECHO_SPARQL1                   } from '../../modules/utils/echo'
include { ECHO  as ECHO_TERMS1                    } from '../../modules/utils/echo'
include { JENA_DESCENDANTS as DESCENDANTS1        } from '../../modules/jena/descendants'

def XSD_NS = "http://www.w3.org/2001/XMLSchema"
def U1087_NS = "https://umr1087.univ-nantes.fr/rdf/"
workflow {
	metadata = [id:"knowledge"]
	versions = Channel.empty()
	multiqc =  Channel.empty()
	rdfdocs = Channel.empty()

	if(params.fasta==null) {
		log.warn("--fasta missing")
		exit -1
		}

	
	PREPARE_ONE_REFERENCE(
			metadata.plus( skip_scatter : true ),
			Channel.fromPath(params.fasta).map{f->[[id:f.baseName],f]}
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
		.map{meta,f->f instanceof List?f:[f]}
		.flatMap()
		.map{gtf->[[id:gtf.name.md5()],gtf]}

	
	DOWNLOAD_ONTOLOGY(
		Channel.of(
		[ [id:"hp"],"https://github.com/obophenotype/human-phenotype-ontology/raw/refs/heads/master/hp-base.owl"],
		[ [id:"doid"],"https://raw.githubusercontent.com/DiseaseOntology/HumanDiseaseOntology/main/src/ontology/doid.owl"],
		[ [id:"go"],"https://current.geneontology.org/ontology/go.owl"],
		[ [id:"mondo"] , "https://github.com/monarch-initiative/mondo/releases/download/v2026-05-05/mondo.owl"],
		[ [id:"bto"], "http://purl.obolibrary.org/obo/bto.owl" ],
		[ [id:"uberon"], "http://purl.obolibrary.org/obo/uberon.owl"],
		[ [id:"efo"], "http://www.ebi.ac.uk/efo/efo.owl"],
		[ [id:"oba"] , "http://purl.obolibrary.org/obo/oba.owl"],
		[ [id:"so"], "https://github.com/The-Sequence-Ontology/SO-Ontologies/raw/refs/heads/master/Ontology_Files/so-simple.owl"]
		).filter{meta,_url->isBlank(params.ontologies_regex) || meta.id.matches("${params.ontologies_regex}")}
		)
	versions = versions.mix(DOWNLOAD_ONTOLOGY.out.versions)
	rdfdocs = rdfdocs.mix(DOWNLOAD_ONTOLOGY.out.rdf)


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
		[[id:"q",sparql_query:
			"""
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
		[[id:"rec.biotype"],file("${moduleDir}/sparql.so2xsl.xsl")],
		JENA_ARQ_SO.out.output
		)
	versions = versions.mix(SPARQLSO2XSL.out.versions)
	

	// now we have the stylesheet, combine both stylesheet and convert RDF
	GENE2RDF_XSL(
		SPARQLSO2XSL.out.xml.map{meta,xsl->[meta,[file("${moduleDir}/gtf2rdf.xsl"),file("${moduleDir}/dict2rdf.xsl"),xsl]]}.first(),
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
	


	if(params.bed!=null) {
		BED_TO_XML(
			PREPARE_ONE_REFERENCE.out.dict,
			[[id:"${params.bed.md5()}"],file(params.bed)]
			)
		versions = versions.mix(BED_TO_XML.out.versions)

		BED2RDF_XSL(
			[[id:"bed2xml"],[file("${moduleDir}/bedxml2rdf.xsl"),file("${moduleDir}/dict2rdf.xsl")]],
			BED_TO_XML.out.xml
			)
		rdfdocs = rdfdocs.mix(BED2RDF_XSL.out.xml)
		}



	TDB_LOADER(
		JENA_DOWNLOAD.out.tdbloader, 
		rdfdocs.map{_meta,f->f}.collect().map{f->[[id:"rdfs"],f.sort()]} 
		)
	versions = versions.mix(TDB_LOADER.out.versions)


	ECHO_TERMS1(
		id:"terms1",
		here_document:true,
		message: "http://purl.obolibrary.org/obo/MONDO_0005267"
		)
	
	DESCENDANTS1(
		JENA_DOWNLOAD.out.tdbquery, 
		TDB_LOADER.out.datadir,
		ECHO_TERMS1.out.output
		)
	
	/*
	BUILD_MONDO_QUERY(
		DESCENDANTS1.out.children,
		[[id:"chunck"],file("${moduleDir}/assets/mondo.01.sparql.m4")]
		)*/

	ECHO_SPARQL1([
		id:"gwas_catalog",
		here_document:true,
		message: """
		PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#>
		PREFIX owl: <http://www.w3.org/2002/07/owl#>
		PREFIX obo: <http://purl.obolibrary.org/obo/>
		PREFIX my: <http://example.org/my#>
		PREFIX rdf: <http://www.w3.org/1999/02/22-rdf-syntax-ns#>
		PREFIX u: <https://umr1087.univ-nantes.fr/rdf/>
		PREFIX dc: <http://purl.org/dc/elements/1.1/>

		select ?chrom ?start5 ?end3 
				(MIN(?p_value ) as ?min_pvalue)
				(GROUP_CONCAT(DISTINCT ?studyTitle; SEPARATOR=";") as ?study_title )
				(GROUP_CONCAT(DISTINCT ?mapped_trait; SEPARATOR=";") as ?trait_id )
				(GROUP_CONCAT(DISTINCT ?trait_name; SEPARATOR=";") as ?trait_tile )
		WHERE {

				VALUES ?cardio_diseases {
						<http://purl.obolibrary.org/obo/MONDO_0005267>
						<http://purl.obolibrary.org/obo/MONDO_0100547>
				}

				?gwasCatEntry   a u:GWASCatalogEntry .
				?gwasCatEntry   u:p-value ?p_value .
				?gwasCatEntry   u:upstream_gene ?upstream_gene_id .
				?gwasCatEntry   u:downstream_gene ?downstream_gene_id .

				?upstream_gene_id a u:Gene .
				?downstream_gene_id a u:Gene .

				?upstream_gene_id u:has_interval ?upstream_interval .
				?downstream_gene_id u:has_interval ?downstream_interval .

				?upstream_interval u:chromosome ?chrom5 .
				?downstream_interval u:chromosome ?chrom3 .
				?upstream_interval u:start ?start5 .
				?upstream_interval u:end ?end5 .
				?downstream_interval u:start ?start3 .
				?downstream_interval u:end ?end3 .

				?chrom5 dc:title ?chrom .


						?gwasCatEntry  u:study ?gwasStudy .
						?gwasStudy dc:title ?studyTitle .
						?gwasStudy u:mappedTrait ?mapped_trait  .
						?mapped_trait rdfs:label ?trait_name .
						?mapped_trait rdfs:subClassOf+ ?cardio_diseases .

				FILTER ( ?chrom5 = ?chrom3 ) .
				} 
		GROUP BY ?chrom ?start5 ?end3
		"""
		])

	TDB_QUERY2(
		JENA_DOWNLOAD.out.tdbquery, 
		TDB_LOADER.out.datadir,
		[[id:"q2"],file("${moduleDir}/assets/mondo.01.sparql")]
		)
	versions = versions.mix(TDB_QUERY2.out.versions)

if(1==2) {
	TDB_QUERY1(
		JENA_DOWNLOAD.out.tdbquery, 
		TDB_LOADER.out.datadir,
		ECHO_SPARQL1.out.output
		)
	versions = versions.mix(TDB_QUERY1.out.versions)


	
	if(params.bed!=null) {
		}

}
	/*
	
	)*/
	/*
	
	XSLTPROC(
		[[id:"xslt"],file("${moduleDir}/../../src/xsl/gtf2rdf.xsl")],
		GTF_TO_XML.out.xml
		)
	versions = versions.mix(XSLTPROC.out.versions)
	*/
}

/*
	
	
	
	PROTEIN_ATLAS([id:"proteinatlas"])

	
	}
*/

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
        xmlns:u="${U1087_NS}"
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
        xmlns:u="${U1087_NS}"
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
        xmlns:u="${U1087_NS}"
  >

 <owl:Class rdf:about="${U1087_NS}StringInteraction">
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
			printf("  <u:treshold  rdf:datatype=\\"${XSD_NS}#double\\">%s</u:treshold>\\n",\$3);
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
        xmlns:u="${U1087_NS}"
  >

 <owl:Class rdf:about="${U1087_NS}GOAEvidence">
		<rdfs:label>goa_evidence</rdfs:label>
		<rdfs:comment>Evidence in GOA (like 'Inferred by Curator')</rdfs:comment>
 </owl:Class>
 
 <owl:Class rdf:about="${U1087_NS}GOAQualifier">
		<rdfs:label>goa_qualifier</rdfs:label>
 </owl:Class> 

 <owl:Class rdf:about="${U1087_NS}GOAEntry">
		<rdfs:label>goa_entry</rdfs:label>
		<rdfs:comment>entry in goa (${url})</rdfs:comment>
 </owl:Class> 
 
EOF

cat << EOF | awk -F '|' '{printf("<u:GOAEvidence rdf:about=\\"${U1087_NS}goa/evidence/%s\\"><dc:title>%s</dc:title><u:weight rdf:datatype=\\"${XSD_NS}#int\\">%d</u:weight></u:GOAEvidence>\\n",\$1,\$2,(NR<3 || \$3==""?0:int(\$3)));}'  >> TMP/goa.rdf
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
	 awk  '{W=0; printf("<u:GOAQualifier rdf:about=\\"${U1087_NS}goa/qualifier/%s\\"><dc:title>%s</dc:title><u:weight rdf:datatype=\\"${XSD_NS}#int\\">%s</u:weight></u:GOAQualifier>\\n",\$1,\$1,int(W));}'  >> TMP/goa.rdf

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
	  printf("  <u:has_qualifier rdf:resource=\\"${U1087_NS}goa/qualifier/%s\\"/>\\n",\$4);
	  printf("  <u:has_evidence rdf:resource=\\"${U1087_NS}goa/evidence/%s\\"/>\\n",\$7);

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
	printf("  <u:p-value  rdf:datatype=\\"${XSD_NS}#double\\">%s</u:p-value>\\n",\$28);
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
        xmlns:u="${U1087_NS}"
  >

 <owl:Class rdf:about="${U1087_NS}GWASCatalogEntry">
		<rdfs:label>gwas_catalog_entry</rdfs:label>
		<rdfs:comment>Entry in gwas catalog (${url})</rdfs:comment>
 </owl:Class> 

 <owl:Class rdf:about="${U1087_NS}GWASCatalogStudy">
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

process GTF2XML {
label "process_single"
tag "${meta.id}"
input:
	tuple val(meta),path(gtf)
output:
	tuple val(meta),path("*.gz"),emit:rdf
script:
	def build = "undefined";
	def ensembl = "undefined"
	if(meta.ucsc_name=="hg38") {
		build= "hg38"
		ensembl= "GRCh38"
		}
	else if(meta.ucsc_name=="hg19") {
		build= "hg19"
		ensembl= "GRCh37"
		}
    def jvm =  task.ext.jvm?:"-Djdk.xml.entityExpansionLimit=0 -Xmx${task.memory.giga}g -Djava.io.tmpdir=TMP  -XX:-UsePerfData"
	def jvarkit = "java ${jvm} -jar \${HOME}/jvarkit.jar"
	def prefix = task.ext.prefix?:"${meta.id}"
"""

mkdir -p TMP

cat << EOF > TMP/gtf.rdf
<?xml version="1.0" encoding="UTF-8" ?>
<rdf:RDF
	xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
        xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
	xmlns:dc="http://purl.org/dc/elements/1.1/"
        xmlns:u="${U1087_NS}"
  >

<u:Build rdf:about="${U1087_NS}build/${build}">
	<u:ucsc_name>${build}</u:ucsc_name>
	<u:ensembl_name>GRCh38</u:ensembl_name>
</u:Build>

EOF

gunzip -c "${gtf}" |\
	awk -F '\t' '(\$3=="gene")' |\
	${jvarkit} gtf2bed -c 'gene_id,gene_name,gene_type'	|\
	awk -F '\t' '{
		if(\$4==".") next;
		gsub(/\\.[0-9]+\$/,"",\$4);
		printf("<u:Gene rdf:about=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\">",\$4);
		printf("<u:id>%s</u:id>",\$4);
		if(\$5!=".")  printf("<u:name>%s</u:name>",\$5);
		if(\$6!=".")  printf("<u:type>%s</u:type>",\$6);
		printf("<u:location>");
			printf("<u:Location>");
	 			printf("<u:build rdf:resource=\\"${U1087_NS}build/${build}\\"/>");
	 			printf("<u:chrom>%s</u:chrom>",\$1);
	 			printf("<u:start rdf:datatype=\\"${XSD_NS}#int\\">%s</u:start>",\$2);
	 			printf("<u:end rdf:datatype=\\"${XSD_NS}#int\\">%s</u:end>",\$3);
			printf("</u:Location>");
		printf("</u:location>");
		printf("</u:Gene>");
	}' >> TMP/gtf.rdf


gunzip -c "${gtf}" |\
	awk -F '\t' '(\$3=="transcript")' |\
	java -jar \${HOME}/jvarkit.jar gtf2bed -c 'gene_id,transcript_id,protein_id' |\
	cut -f4,5,6 |\
	sort -T . |\
	uniq |\
	awk -F '\t' '{
		if(\$1==".") next;
		if(\$2=="." && \$3==".") continue;
		gsub(/\\.[0-9]+\$/,"",\$1);
		gsub(/\\.[0-9]+\$/,"",\$2);
		gsub(/\\.[0-9]+\$/,"",\$3);
		if(\$2!=".") {
			printf("<u:Transcript rdf:about=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\">",\$2);
			printf("<u:has_gene rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\">",\$1);
			printf("<u:Transcript>\\n");

			if(\$3!=".") {
				printf("<u:Protein rdf:about=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\">",\$3);
				printf("<u:has_transcript rdf:resource=\\"http://rdf.ebi.ac.uk/resource/ensembl/%s\\">",\$2);
				printf("<u:Protein>\\n");
				}
			}

	}' >> TMP/gtf.rdf



cat << EOF >> TMP/gtf.rdf
</rdf:RDF>
EOF

gzip TMP/gtf.rdf

mv TMP/gtf.rdf.gz "${prefix}.gtf.rdf.gz"
"""

stub:
def prefix = task.ext.prefix?:"${meta.id}"
"""
touch versions.yml "${prefix}.gtf"
gzip "${prefix}.gtf"
"""
}


process BUILD_MONDO_QUERY {
input:
	tuple val(meta ),path(terms)
	tuple val(meta2),path(sparql_m4)
output:
	tuple val(meta),path("*.sparql")
script:
"""
mkdir -p TMP
cut -f 1 ${terms} | awk '(\$1!="uri")' > TMP/terms.txt

"""
}
