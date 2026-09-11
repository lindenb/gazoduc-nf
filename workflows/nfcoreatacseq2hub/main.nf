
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

include { BED_TO_BIGBED  as BED_TO_BIGBED1    } from '../../modules/ucsc/bed2bigbed/main.nf'
include { BED_TO_BIGBED  as BED_TO_BIGBED2    } from '../../modules/ucsc/bed2bigbed/main.nf'
include { ECHO as ECHO1                       } from '../../modules/utils/echo'
include { ECHO as ECHO2                       } from '../../modules/utils/echo'
include { parseBoolean                        } from '../../modules/utils/functions.nf'
include { FAI_TO_BUILD                        } from '../../modules/samtools/fai2build'

def _stripSuffixes(def s, def suffixes) {
    def matched = suffixes.find { x -> x.length() < s.length() && s.endsWith(x) }
    if (matched == null) return s
    return _stripSuffixes(s.substring(0, s.length() - matched.length()), suffixes)
    }

def removeSuffixes(def s) {
        def suffixes = [
                ".broadPeak",
                ".narrowPeak",
                ".bw",".bigWig",".bigBed",
                ".mRp_peaks",".mRp",
                ".clN_peaks",".clN"
                ]
        return  _stripSuffixes(s, suffixes);
        }


workflow {

    track_ch = channel.empty()
    tozip_ch = channel.empty()
    
    if(params.base==null) {
        exit(-1,"params.base is undefined")
        }

    fai_ch= channel.fromPath("${params.base}/genome/genome.fa.fai")
        .map{f->[[id:"genome"],f]}
        .view()

    FAI_TO_BUILD(fai_ch)
    fai_ch = FAI_TO_BUILD.out.csv.splitCsv(sep:',',header:true)
        .join(fai_ch)
        .map{_meta1,meta2,fai->[meta2,fai]}
        .view()

    /** CONSENSUS *********************************************************/
    consensus_ch = channel.empty()

    if(parseBoolean(params.with_merged_replicate)) {
        consensus_ch = consensus_ch.mix(
            channel.fromPath("${params.base}/bwa/merged_replicate/macs2/narrow_peak/consensus/*.bed")
            .map{f->[[id:f.name,merge_type:"merged_replicate"],f]}
            )
        }
    
    if(parseBoolean(params.with_merged_library)) {
        consensus_ch = consensus_ch.mix(
            channel.fromPath("${params.base}/bwa/merged_library/macs2/narrow_peak/consensus/*.bed")
            .map{f->[[id:f.name,merge_type:"merged_library"],f]}
            )
        }
    
    ECHO1([id:"consensus",
        here_document:true,
        message: """
            table consensus
                "consensus"
                (
                string   chrom;            "Reference sequence chromosome or scaffold"
                uint     chromStart;       "Start position in chrom"
                uint     chromEnd;         "End position in chrom"
                )
        """
        ])


    dispatch_ch = consensus_ch.combine(fai_ch).combine(ECHO1.out.output)
        .multiMap{meta1,bed,meta2,fai,meta3,schema->
            bed : [meta1,bed]
            schema : [meta3,schema]
            fai: [meta2,fai]
            }

    BED_TO_BIGBED1(
        dispatch_ch.bed,
        dispatch_ch.schema,
        dispatch_ch.fai
        )


track_ch = track_ch.mix(
    BED_TO_BIGBED1.out.bigBed.map{meta,f->"""
        
track ${f.name.md5()}
name ${f.name}
bigDataUrl ${f.name}
shortLabel ${f.name}
longLabel ${f.name} ${meta.merge_type}
type bigBed
autoScale on
visibility squish
descriptionUrl index.html


"""})
    

     tozip_ch = tozip_ch.mix(BED_TO_BIGBED1.out.bigBed.map{_meta,f->f})


    /** NARROW_PEAK  *********************************************************/
    narrow_ch = channel.empty()
    if(parseBoolean(params.with_merged_replicate)) {
        narrow_ch = narrow_ch.mix(
            channel.fromPath("${params.base}/bwa/merged_replicate/macs2/narrow_peak/*.narrowPeak")
            .map{f->[[id:f.name,merge_type:"merged_replicate",sample:removeSuffixes(f.name)],f]}
            )
        }
    if(parseBoolean(params.with_merged_library)) {
        narrow_ch = narrow_ch.mix(
            channel.fromPath("${params.base}/bwa/with_merged_library/macs2/narrow_peak/*.narrowPeak")
            .map{f->[[id:f.name,merge_type:"merged_library",sample:removeSuffixes(f.name)],f]}
            )
        }

    
    
    
    // https://genome.ucsc.edu/goldenpath/help/examples/bigNarrowPeak.as
    ECHO2([id:"narrow",
        here_document:true,
        message: """
        table bigNarrowPeak
        "BED6+4 Peaks of signal enrichment based on pooled, normalized (interpreted) data."
        (
            string chrom;        "Reference sequence chromosome or scaffold"
            uint   chromStart;   "Start position in chromosome"
            uint   chromEnd;     "End position in chromosome"
            string name;	 "Name given to a region (preferably unique). Use . if no name is assigned"
            uint   score;        "Indicates how dark the peak will be displayed in the browser (0-1000) "
            char[1]  strand;     "+ or - or . for unknown"
            float  signalValue;  "Measurement of average enrichment for the region"
            float  pValue;       "Statistical significance of signal value (-log10). Set to -1 if not used."
            float  qValue;       "Statistical significance with multiple-test correction applied (FDR -log10). Set to -1 if not used."
            int   peak;         "Point-source called for this peak; 0-based offset from chromStart. Set to -1 if no point-source called."
        )
        """
        ])

    dispatch_ch = narrow_ch.combine(fai_ch).combine(ECHO2.out.output)
        .multiMap{meta1,bed,meta2,fai,meta3,schema->
            bed : [meta1,bed]
            schema : [meta3,schema]
            fai: [meta2,fai]
            }
    BED_TO_BIGBED2(
        dispatch_ch.bed,
        dispatch_ch.schema,
        dispatch_ch.fai
        )

     tozip_ch = tozip_ch.mix(BED_TO_BIGBED2.out.bigBed.map{_meta,f->f})

    /** BIGWIG  *********************************************************/
    bigwig_ch = channel.empty()
    if(parseBoolean(params.with_merged_replicate)) {
        bigwig_ch = bigwig_ch.mix(
            channel.fromPath("${params.base}/bwa/merged_replicate/bigwig/*.bigWig")
            .map{f->[[id:f.name,merge_type:"merged_replicate",sample:removeSuffixes(f.name)],f]}
            )
        }
    if(parseBoolean(params.with_merged_library)) {
        bigwig_ch = bigwig_ch.mix(
            channel.fromPath("${params.base}/bwa/with_merged_library/bigwig/*.bigWig")
            .map{f->[[id:f.name,merge_type:"merged_library",sample:removeSuffixes(f.name)],f]}
            )
        }

     tozip_ch = tozip_ch.mix(bigwig_ch.map{_meta,f->f})

    /* combine bigwig and narrowPeak */
    

    track_ch = track_ch.mix(bigwig_ch
        .mix(narrow_ch)
        .map{meta,_f->[id:meta.sample,merge_type:meta.merge_type,sample:meta.sample]}
        .unique()
        .map{meta->"""

#########################################################

track ${"${meta.sample}.${meta.merge_type}".md5()}
superTrack on show
shortLabel  ${meta.sample} ${meta.merge_type}
longLabel ${meta.sample} ${meta.merge_type}
descriptionUrl index.html


"""
	})


track_ch = track_ch.mix(
    bigwig_ch .map{meta,f->"""

        track ${f.name.md5()}
	parent ${"${meta.sample}.${meta.merge_type}".md5()}
        name ${f.name}
        bigDataUrl ${f.name}
        shortLabel ${f.name}
	longLabel ${f.name} ${meta.sample} ${meta.merge_type}
	descriptionUrl index.html
        type bigWig
        autoScale on
        visibility full

"""})
    

track_ch = track_ch.mix(
	BED_TO_BIGBED2.out.bigBed
    		.map{meta,f->"""

	track ${f.name.md5()}
        parent ${"${meta.sample}.${meta.merge_type}".md5()}
        name ${f.name}
        bigDataUrl ${f.name}
        shortLabel ${f.name}
	longLabel ${f.name} ${meta.sample} ${meta.merge_type}
	descriptionUrl index.html
        type bigNarrowPeak
        autoScale on
        visibility full

"""})
    

    ZIP_IT(
        fai_ch,
	track_ch.collect().map{ss->ss.join("\n")},
	tozip_ch.collect().map{a->a.sort()}
         )
    }

process ZIP_IT {
label "process_single"
tag "${meta1.id}"
input:
    tuple val(meta1),path(_fai)
    val(trackDb)
    path(files)
output:
    tuple val(meta1),path("*.zip"),emit:zip
script:
    def title=task.ext.title?:"${params.title}"
"""
cat << EOF > index.html
<html>
    <head>
        <title>${title}</title>
    </head>
    <body>
        <h1>${title}</h1>
        base was <code>${params.base}</code>
    </body>
</html>
EOF

cat << EOF > genomes.txt
genome ${meta1.ucsc_name}
trackDb ./trackDb.txt
EOF

cat << EOF > hub.txt
hub ${title}
shortLabel ${title}
longLabel ${title}
genomesFile genomes.txt
descriptionUrl index.html
email me@univ-nantes.fr
EOF

cat << EOF > trackDb.txt
${trackDb}
EOF

zip -0j archive.zip index.html genomes.txt hub.txt trackDb.txt \\
    ${files.join(" ")}

"""
}
