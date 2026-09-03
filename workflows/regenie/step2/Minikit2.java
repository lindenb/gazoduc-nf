import java.io.Closeable;
import java.io.DataInputStream;
import java.io.DataOutputStream;
import java.io.EOFException;
import java.io.IOException;
import java.io.PrintWriter;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.Set;
import java.util.stream.Collectors;

import com.beust.jcommander.Parameter;
import com.beust.jcommander.ParametersDelegate;
import com.github.lindenb.jvarkit.bed.BedLineReader;
import com.github.lindenb.jvarkit.io.IOUtils;
import com.github.lindenb.jvarkit.iterator.EqualRangeIterator;
import com.github.lindenb.jvarkit.jcommander.Launcher;
import com.github.lindenb.jvarkit.lang.CharSplitter;
import com.github.lindenb.jvarkit.lang.StringUtils;
import com.github.lindenb.jvarkit.log.Logger;
import com.github.lindenb.jvarkit.so.SequenceOntologyTree;
import com.github.lindenb.jvarkit.util.picard.AbstractDataCodec;
import com.github.lindenb.jvarkit.util.vcf.predictions.AnnPredictionParser;
import com.github.lindenb.jvarkit.util.vcf.predictions.AnnPredictionParserFactory;
import com.github.lindenb.jvarkit.util.vcf.predictions.VepPredictionParser;
import com.github.lindenb.jvarkit.util.vcf.predictions.VepPredictionParserFactory;

import htsjdk.samtools.util.CloseableIterator;
import htsjdk.samtools.util.CoordMath;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalTreeMap;
import htsjdk.samtools.util.Locatable;
import htsjdk.samtools.util.SortingCollection;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFHeader;
import htsjdk.variant.vcf.VCFIterator;
import htsjdk.variant.vcf.VCFIteratorBuilder;

public class Minikit2 extends Launcher {
	private static final Logger LOG = Logger.of(Minikit2.class);
	
    @Parameter(names={"--windows"},description="win-size,win-shift,win-size,win-shift,...")
    private String windows_str="";
    @Parameter(names={"--bed"},description="atac bed CHROM/START/END/TITLE")
    private Path atacBedFile = null;
	@Parameter(names={"-o","--output"},description="output dir.",required = true)
	private Path outputDir=null;
	@Parameter(names={"--prefix"},description="prefix for output files")
	private String filePrefix = "chunk";
	@Parameter(names={"-N"},description="max item per file chunck. -1: no limit ")
	private int max_items= 500_000;
	@Parameter(names={"--gzip","-Z"},description="compress output files")
	private boolean gzip_files=false;
	@Parameter(names={"--reserve"},description="reserve 'n' output files of non-overlaping gene/target")
	private int reserve_output = 20;
	@ParametersDelegate
	private WritingSortingCollection writingSortingCollection = new WritingSortingCollection();

	//private final Map<String,Prediction> predictions_hash = new HashMap<>();

	
	 
	/** output file: treemap of non overlapping gene/mask */
	private class Output implements Closeable{
		private final int index;
		private int count_written=0;
		private int batch_size=0;
		PrintWriter annot = null;
		PrintWriter setfile = null;
		PrintWriter mask = null;
		final Set<String> seen_masks = new HashSet<>();
		final IntervalTreeMap<Target> treeMap = new IntervalTreeMap<>();
		Output(int index) {
			this.index=index;
			}
		void prepare(final PrintWriter manifest) throws IOException {
			if(Minikit2.this.max_items>0 && count_written>=Minikit2.this.max_items ) {
				close();
				count_written=0;
				batch_size++;
				}
			if(count_written==0) {
				final String prefix = String.format("%s%03d_%03d.",filePrefix,this.index, this.batch_size);
				final String suffix = ".txt"+(gzip_files?".gz":"");
				final Path p1 = outputDir.resolve(prefix+"annot"+suffix);
				final Path p2 = outputDir.resolve(prefix+"setfile"+suffix);
				final Path p3 = outputDir.resolve(prefix+"mask"+suffix);
				this.annot = IOUtils.openPathForPrintWriter(p1);
				this.setfile = IOUtils.openPathForPrintWriter(p2);
				this.mask = IOUtils.openPathForPrintWriter(p3);
				manifest.print(p1.toString());
				manifest.print("\t");
				manifest.print(p2.toString());
				manifest.print("\t");
				manifest.print(p3.toString());
				manifest.println();
				}
			count_written++;
			}
		@Override
		public void close() {
			if(count_written>0) 
				{
				for (final String mask_name : this.seen_masks) {
					this.mask.print(mask_name);
					this.mask.print("\t");
					this.mask.print(mask_name);
					this.mask.println();
					}
				
				this.annot.flush();
				this.setfile.flush();
				this.mask.flush();
				this.annot.close();
				this.setfile.close();
				this.mask.close();
				this.seen_masks.clear();
				}
			}
		}
	
	/** min max of a gene */
	private static class Target {
		String contig;
		int start;
		int end;
		Output output=null;
		}

	/** Tuple Gene+Mask */
	private static class GeneAndMask {
		String gene;
		String mask;
		
		GeneAndMask() {
			this(null,null);
			}
		GeneAndMask(final String gene,final String mask) {
			this.gene = gene;
			this.mask = mask;
			}
		
		@Override
		public boolean equals(final Object obj) {
			if(obj==this) return true;
			if(obj==null) return false;
			final GeneAndMask g=GeneAndMask.class.cast(obj);
			return this.gene.equals(g.gene) && this.mask.equals(g.mask);
			}
		
		int compareGeneAndMask(final GeneAndMask o) {
			int i = this.gene.compareTo(o.gene);
			if(i!=0) return i;
			i = this.mask.compareTo(o.mask);
			return i;
			}
		
		@Override
		public int hashCode() {
			return gene.hashCode()%31 *  mask.hashCode();
			}
		
		@Override
		public String toString() {
			return gene+":"+mask;
			}
		}
	
	/**
	 * A Variant associated to a Gene and a mask
	 */
	private static class Variation extends GeneAndMask implements Locatable {
		String contig;
		int pos;
		String id;
		
		int compareVariation(final Variation o) {
			int i = this.compareGeneAndMask(o);
			if(i!=0) return i;
			i = this.contig.compareTo(o.contig);
			if(i!=0) return i;
			i = Integer.compare(this.pos, o.pos);
			if(i!=0) return i;
			i = this.id.compareTo(o.id);
			return i;
			}
		
		@Override public String getContig() { return contig; }
		@Override public int getStart() { return pos; }
		@Override public int getEnd() { return pos; }
		@Override
		public String toString() {
			return contig+":"+pos+":"+id+":"+gene+":"+mask;
			}
		}


	/**
	 * How to serialize a Variation
	 */
	private static class VariationCodec extends AbstractDataCodec<Variation> {
		@Override
		public void encode(final DataOutputStream dos, final Variation variant) throws IOException {
			dos.writeUTF(variant.contig);
			dos.writeInt(variant.pos);
			dos.writeUTF(variant.id);
			dos.writeUTF(variant.gene);
			dos.writeUTF(variant.mask);
		}

		@Override
		public Variation decode(final DataInputStream dis) throws IOException {
			final Variation v = new Variation();
			try {
				v.contig = dis.readUTF();
			} catch (EOFException err) {
				return null;
			}
			v.pos = dis.readInt();
			v.id = dis.readUTF();
			v.gene = dis.readUTF();
			v.mask = dis.readUTF();
			return v;
			}

		@Override
		public VariationCodec clone() {
			return new VariationCodec();
		}
	}
	
	private static String fixContig(final String ctg) {
		//if(ctg.equals("X") || ctg.equals("chrX")) return "23";
		//if(ctg.equals("Y") || ctg.equals("chrY")) return "24";
		if(ctg.startsWith("chr")) return ctg.substring(3);
		return ctg;
		}

    
    private static class SlidingWindow {
    	int win_size;
    	int win_shift;
    	String getName() {
    		return "sliding_"+win_size+"_"+win_shift;
    		}
    	}
    
   
    private boolean isValidContig(final String ctg) {
    	return ctg!=null && ctg.matches("(chr)?[0-9XY]+");
    	}

    
    private static String removeEnsemblVersion(final String s) {
        if(!(s.startsWith("ENST")) || s.startsWith("ENSG")) return s;
        final int i= s.lastIndexOf(".");
        if(i<=0) return s;
        return s.substring(0,i);
        }
    
     private static String makeID(final VariantContext vc) {
        return String.join(":",
            fixContig(vc.getContig()),
            String.valueOf(vc.getStart()),
            vc.getReference().getDisplayString(),
            vc.getAlternateAllele(0).getDisplayString()
            );
        }


	private Variation makeVariation(final GeneAndMask geneMAsk,final VariantContext ctx) {
		final Variation v=new Variation();
		v.mask = geneMAsk.mask;
		v.gene = geneMAsk.gene;
		v.contig = fixContig(ctx.getContig());
		v.pos = ctx.getStart();
    	v.id = makeID(ctx);
		return v;
		}

	private Target updateTargets(final Map<GeneAndMask,Target> target_hash, final GeneAndMask geneMAsk,final VariantContext ctx)
		{
		final int pos= ctx.getStart();
		Target t = target_hash.getOrDefault(geneMAsk,null);
		if(t==null) {
			t =  new Target();
			t.contig = fixContig(ctx.getContig());
			t.start =  pos;
			t.end = pos;
			target_hash.put(geneMAsk, t);
			}
		t.start = Math.min(t.start, pos);
		t.end = Math.max(t.end, pos);
		return t;
		}
	
	/** fetch SO terms from list of labels */
	private static Set<SequenceOntologyTree.Term> getTerms(final SequenceOntologyTree soTree,String...terms) {
		return Arrays.stream(terms)
	    		.flatMap(T->soTree.getTermByLabel(T).getAllDescendants().stream())
	    		.collect(Collectors.toSet())
	    		;
		}
	
	@Override
	public int doWork(final List<String> args) {
        final IntervalTreeMap<List<Interval>> intervalTreeMapATAC = new IntervalTreeMap<>();
        final List<SlidingWindow> slidingWindows = new ArrayList<>();
		//Path tmpFile=null;
		final List<Output>  outputs = new ArrayList<>();
		try {
    		/** read ATAC seq BED FILE */
    		if(this.atacBedFile!=null) {
    			 try(BedLineReader br = new BedLineReader(this.atacBedFile)) {
                     br.stream()
                     		.filter(T->isValidContig(T.getContig()))
                     		.map(T->{
								String t= T.getOrDefault(3, "");
								if(StringUtils.isBlank(t) || t.equals(".")) {
								t= fixContig(T.getContig())+":"+T.getStart()+"-"+T.getEnd();
								}
								return new Interval(fixContig(T.getContig()),T.getStart(),T.getEnd(),false,t);
								})
                            .forEach(RGN->{
                                     List<Interval> L = intervalTreeMapATAC.get(RGN);
                                     if(L==null) {
                                             L = new ArrayList<>();
                                             intervalTreeMapATAC.put(RGN,L);
                                             }
                                     L.add(RGN);
                             });
                     }
             	}
    		if(!StringUtils.isBlank(this.windows_str)) {
				final String[] tokens = CharSplitter.COMMA.split(this.windows_str.trim());
				if(tokens.length%2!=0) {
					LOG.error("extpected %2==0 number of tokens in "+this.windows_str);
					return -1;
					}
				
				for(int i=0;i+1< tokens.length;i+=2) {
					final SlidingWindow w = new SlidingWindow();
					w.win_size = Integer.parseInt(tokens[i+0]);
					w.win_shift= Integer.parseInt(tokens[i+1]);
					slidingWindows.add(w);
					}
				}

			
			
			//final Pattern spaces_regex = Pattern.compile("[ \t]");
			final Map<GeneAndMask, Target> target_hash = new HashMap<>(50_000);
			
 			
			
			final SortingCollection<Variation> sorter = SortingCollection.newInstance(
					Variation.class,
					new VariationCodec(),
					(A, B) -> A.compareVariation(B),
					writingSortingCollection.getMaxRecordsInRam(),
					writingSortingCollection.getTmpPaths()
					);
			sorter.setDestructiveIteration(true);
			
			final String input = oneFileOrNull(args);

            try(VCFIterator iter = StringUtils.isBlank(input)?new VCFIteratorBuilder().open(stdin()):new VCFIteratorBuilder().open(input)) {
                final VCFHeader header = iter.getHeader();
                final SequenceOntologyTree soTree = com.github.lindenb.jvarkit.so.SequenceOntologyTree.getInstance();

                final AnnPredictionParser annParser = new AnnPredictionParserFactory().header(header).get();

                final Set<SequenceOntologyTree.Term> altering_terms  = getTerms(soTree, "protein_coding","splice_site_variant");
                final Set<SequenceOntologyTree.Term> splice_terms  = getTerms(soTree, "splice_site_variant");
                final Set<SequenceOntologyTree.Term> exon_terms  = getTerms(soTree, "exon_variant");
                final Set<SequenceOntologyTree.Term> intron_terms  = getTerms(soTree, "intron_variant");
                final Set<SequenceOntologyTree.Term> transcript_terms  = getTerms(soTree, "transcript_variant");
                final Set<SequenceOntologyTree.Term> utr_terms  = getTerms(soTree, "UTR_variant");

                
                while(iter.hasNext()) {
                	final VariantContext ctx= iter.next();
                	if(!isValidContig(ctx.getContig())) continue;
                	
                	
                	for(String region_name: intervalTreeMapATAC.getOverlapping(ctx).stream().flatMap(B->B.stream().map(C->C.getName())).collect(Collectors.toSet())) {
                		final GeneAndMask gm=new GeneAndMask(region_name,"custom_region");
                		updateTargets(target_hash, gm, ctx);
                		sorter.add(makeVariation(gm,ctx));
                		}
                	
                	for(SlidingWindow win: slidingWindows) {
                		int pos1 = 1 + ctx.getStart()-(ctx.getStart()%win.win_size);
                		while(pos1 <= ctx.getEnd()) {
                			if(CoordMath.overlaps(ctx.getStart(), ctx.getEnd(), pos1, pos1+win.win_size-1)) {
                				final GeneAndMask gm=new GeneAndMask(
            						"win_"+Math.max(pos1, 1)+"_"+Math.max(pos1+win.win_size-1, 1),
            						win.getName()
                					);
                				updateTargets(target_hash, gm, ctx);
                				sorter.add(makeVariation(gm,ctx));
                				}
                			pos1+= win.win_shift;
                			}
                		}
                	
                	
                	
                    for(AnnPredictionParser.AnnPrediction pred: annParser.getPredictions(ctx)) {
                        final Set<String> types = new HashSet<>();
                        types.add("all");

                        final  Set<SequenceOntologyTree.Term> vc_terms = pred.getSOTerms();

                        if(vc_terms.stream().anyMatch(T->altering_terms.contains(T))) {
                            types.add("protein_altering");
                            }
                        if(vc_terms.stream().anyMatch(T->splice_terms.contains(T))) {
                            types.add("splice");
                            }
                        if(vc_terms.stream().anyMatch(T->exon_terms.contains(T))) {
                            types.add("exon");
                            }
						if(vc_terms.stream().anyMatch(T->intron_terms.contains(T))) {
                            types.add("intron");
                            }
                        if(vc_terms.stream().anyMatch(T->utr_terms.contains(T))) {
                            types.add("utr");
                            }
						if(vc_terms.stream().anyMatch(T->transcript_terms.contains(T))) {
                            types.add("transcript");
                            }
						
                        final Set<String> names = new HashSet<>();
                    	final String gene_id =  removeEnsemblVersion(pred.getGeneId());
                    	if(!StringUtils.isBlank(gene_id)) {
                    		names.add(gene_id);
                    		}
                    	final String gene_name =  pred.getGeneName();
                    	if(!StringUtils.isBlank(gene_name)) {
                    		names.add(gene_name);
                    		}
                    	final String feature_id =  removeEnsemblVersion(pred.getFeatureId());
                        if(!StringUtils.isBlank(feature_id)) {
                    		names.add(feature_id);
                    		}
                        for(String t: types) {
                        	for(String n: names) {
                				final GeneAndMask gm=new GeneAndMask(n,t);
                				updateTargets(target_hash, gm, ctx);
                				sorter.add(makeVariation(gm,ctx));
                        		}
                        	}
                        }
                	
                	}/* end loop over variants */
                    
        		} /* end vcf iterator */
			
			sorter.doneAdding();
			
			final Random choose_any_output =  new Random(0L);
			while(outputs.size()< Math.max(2, this.reserve_output)) {
				outputs.add(new Output(outputs.size()));
				}
			/** assign an output to each target */
			for(Target t:target_hash.values()) {
				final Interval loc = new Interval(t.contig, t.start, t.end);
				/** list of output that do not overlap with loc */
				final List<Output> available_output = outputs.stream().
						filter(O->!O.treeMap.containsOverlapping(loc)).
						collect(Collectors.toList());
				Output output = null;
				/* no output is available */
				if(available_output.isEmpty()) {
					output = new Output(outputs.size());
					outputs.add(output);
					}
				else
					{
					/* choose random output */
					output = available_output.get(choose_any_output.nextInt(available_output.size()));
					}
				if(output.treeMap.containsOverlapping(loc) ) {
					throw new IllegalStateException("found overlap ?");
					}
				/* add current target to output.treemap */
				output.treeMap.put(loc, t);
				t.output =output;
				}

			try(PrintWriter manifestW = IOUtils.openPathForPrintWriter(this.outputDir.resolve("manifest.tsv"))) {
			try (CloseableIterator<Variation> iter0 = sorter.iterator()) {
				try (EqualRangeIterator<Variation> iter = new EqualRangeIterator<>(iter0, (A, B) -> A.compareGeneAndMask(B))) {
					while (iter.hasNext()) {
						final List<Variation> gene_variants = iter.next();
						
						// sort and remove duplicates, if any
						Collections.sort(gene_variants,(A,B)->{
							int i = A.contig.compareTo(B.contig);
							if(i!=0) return i;
							i = Integer.compare(A.pos, B.pos);
							if(i!=0) return i;
							i = A.id.compareTo(B.id);
							return i;
							});
						int x=0;
						while(x+1< gene_variants.size()) {
							final Variation v1 = gene_variants.get(x  );
							final Variation v2 = gene_variants.get(x+1);
							if(v1.pos==v2.pos && v1.contig.equals(v2.contig) && v1.id.equals(v2.id)) {
								gene_variants.remove(x+1);
							} else {
								x++;
								}
							}
						final Variation first = gene_variants.get(0);
						final GeneAndMask gam = new GeneAndMask(first.gene,first.mask);
						final Target target = target_hash.get(first);
						if(target==null) throw new IllegalStateException(gam.toString());
						final Output output =  target.output;
						output.prepare(manifestW);
						
						
						for (Variation v : gene_variants) {
							output.annot.print(v.id);
							output.annot.print(" ");
							output.annot.print(v.gene);
                            output.annot.print(" ");
							output.annot.print(v.mask);
							output.annot.println();
							
							output.seen_masks.add(v.mask);
							}
						output.setfile.print(first.gene);// gene
						output.setfile.print("\t");
						output.setfile.print(first.contig);// contig
						output.setfile.print("\t");
						output.setfile.print(gene_variants.stream().mapToInt(it -> it.pos).min().getAsInt());//d physical position for the set/gene
						output.setfile.print("\t");
						output.setfile.print(gene_variants.stream().map(it -> it.id).collect(Collectors.joining(",")));
						output.setfile.println();
						}
					}
				}
			manifestW.flush();
			}
			sorter.cleanup();
			
			
			for(Output o: outputs) {
				o.close();
				}
			return 0;
		} catch (final Throwable err) {
			LOG.error(err);
			return -1;
		} finally {
				
			//if(tmpFile!=null) Files.deleteIfExists(tmpFile);
			for(Output o: outputs) {
				o.close();
			}
		}
	}

	public static void main(final String[] args) {
		new Minikit2().instanceMainWithExit(args);
	}
}
