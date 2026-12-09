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
include { FAI2BED              } from '../../../modules/samtools/fai2bed'
include { BED_TO_XML           } from '../../../modules/gazoduc-nf/jvarkit/bed2xml'
include { XSLTPROC             } from '../../../modules/gazoduc-nf/xsltproc'

workflow FAI_TO_SVG {
take:
    _metadata
    fai
    dict
main:
    versions = channel.empty()
    multiqc  = channel.empty()

    FAI2BED(fai)
    versions = versions.mix(FAI2BED.out.versions)

    
    BED_TO_XML(
        dict,
        FAI2BED.out.bed
        )
    versions = versions.mix(BED_TO_XML.out.versions)
   
    genome_length_ch = BED_TO_XML.out.dict
            .splitCsv(sep:'\t',header:false)
            .filter{t->t[1][0]=="@SQ"}
	    .map { meta, tokens ->
 		def lenToken = tokens.find { t -> t.startsWith("LN:") }
		def len = lenToken ? (lenToken.substring(3) as long) : 0L
		return [meta, len]
		}
            .groupTuple()
            .map{meta,lengths->[meta,lengths.sum()]}

    dict2 = BED_TO_XML.out.dict
        .join(genome_length_ch)
        .map{meta1,dict2,genome_size->[meta1.plus(genome_length:genome_size),dict2]}
       

    XSLTPROC(
        [[id:"no_stylesheet"],"${moduleDir}/../../../src/xsl/fai2svg.xsl"],
        BED_TO_XML.out.xml
        )
    versions = versions.mix(XSLTPROC.out.versions)
emit:
    versions = versions
    multiqc = multiqc
    dict = dict2
    svg = XSLTPROC.out.xml
}
