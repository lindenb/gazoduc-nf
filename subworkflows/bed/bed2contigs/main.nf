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
include {parseBoolean  } from '../../../modules/utils/functions.nf'

/**
add 'contig' to meta

metadata.first_line==true assume that there is only one chrom per bed and so we only need the first line
**/
workflow BED_TO_CONTIGS {
 take:
    metadata
    bed_ch // [meta,bed]
 main:
    if(metadata.first_line==null) {
        exit(-1,"BED_TO_CONTIG: first_line undefined")
        }

    bed_ch = bed_ch.map{meta,bed->[meta,bed,bed]} // duplicate bed for splitCsv below

    if(parseBoolean(metadata.first_line)) {
        bed_ch = bed_ch
                .splitCsv(header:false,sep:'\t',limit:1) // limit to one row per bed
                .map{meta,row,bed->[meta,row[0],bed]}//extract first column (chromosome)
                .map{meta,chrom,bed->[meta.plus([contig:chrom]),bed]}
        }
    else
        {
         bed_ch = bed_ch
                .splitCsv(header:false,sep:'\t')
                .map{meta,row,bed->[meta,row[0],bed]}//extract first column (chromosome)
                .unique()
                .map{meta,chrom,bed->[meta.plus([contig:chrom]),bed]}
        }
emit:
    bed = bed_ch
    versions = channel.empty()
}