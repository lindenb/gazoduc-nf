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
import java.util.*;
import java.util.stream.*;
import java.io.*;
import java.nio.file.Files;
import java.nio.file.Paths;

import org.apache.jena.query.*;
import org.apache.jena.tdb1.*;
import org.apache.jena.tdb2.*;
import org.apache.jena.rdf.model.*;
import org.apache.jena.riot.*;
import org.apache.jena.vocabulary.*;


public class Minikit
	{
	
	private static class Term {
		private final Resource rsrc;
		private final Resource relation ;
		private final Resource parent ;
		Term(final Resource rsrc) {
			this(rsrc,null,null);
			}
		Term(final Resource rsrc,final Resource relation, final Resource parent) {
			this.rsrc = rsrc;
			this.relation = relation;
			this.parent = parent;
			}
		@Override
		public boolean equals(final Object o) {
			if(o==this) return true;
			if(o==null ||  !(o instanceof Term)) return false;
			return this.rsrc.equals(Term.class.cast(o).rsrc);
			}
		@Override
		public int hashCode() {
			return this.rsrc.hashCode();
			}
		@Override
		public String toString() {
			return this.rsrc.toString();
		}
	}

	private Stream<Statement> query(final Model model,final Resource subject,final Property prop,final RDFNode obj) {
		final List<Statement> L=new ArrayList<>();
		final StmtIterator r = model.listStatements(subject,prop,obj);
		while(r.hasNext()) {
			final Statement stmt = r.next();
			L.add(stmt);
			}
		r.close();
		return L.stream();
		}
	
	private Resource getType(final Model model,final Resource root) {
		return query(model,root,RDF.type,null)
			.filter(S->S.getObject().isResource())
			.map(R->R.getObject().asResource())
			.findFirst()
			.orElse(null);
		}

	private String getLabel(final Model model,final Resource root) {
		if(root.equals(RDFS.subClassOf)) return "rdfs:subClassOf";
		return query(model,root,RDFS.label,null)
			.filter(S->S.getObject().isLiteral())
			.map(R->R.getObject().asLiteral())
			//.filter(L->L.getLanguage()==null || L.getLanguage().isEmpty())
			.map(L->L.getString())
			.findFirst()
			.orElse(root.toString());
		}
	
	private Set<Term> scanSubClassOf(final Model model,final Resource root) {
		return query(model,null,RDFS.subClassOf,root)
			.filter(S->!S.getSubject().isAnon())
			.map(S->S.getSubject())
			.map(r->new Term(r,RDFS.subClassOf,root))
			.collect(Collectors.toSet());
		}
	
	/*
	<owl:Class rdf:about="http://purl.obolibrary.org/obo/GO_1904731">
        <rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/GO_1904480"/>
        <rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/GO_1904729"/>
        <rdfs:subClassOf>
            <owl:Restriction>
                <owl:onProperty rdf:resource="http://purl.obolibrary.org/obo/RO_0002213"/>
                <owl:someValuesFrom rdf:resource="http://purl.obolibrary.org/obo/GO_0098856"/>
            </owl:Restriction>
        </rdfs:subClassOf>
        <rdfs:label>positive regulation of intestinal lipid absorption</rdfs:label>
    </owl:Class>
    

	*/

	private Set<Term> sanSomeValuesFrom(final Model model,final Resource root) {
		return query(model,null, OWL.someValuesFrom, root)
			.filter(stmt->{
				final Resource rdf_type = getType(model,stmt.getSubject());
				return OWL.Restriction.equals(rdf_type);
				})
			.map(stmt->stmt.getSubject())
			.flatMap(subject->{
				final Resource rel=query(model,subject,OWL.onProperty,null)
					.map(S->S.getObject())
					.filter(P->P.isResource())
					.map(P->P.asResource())
					.findFirst()
					.orElse(null);

				return scanSubClassOf(model,subject)
					.stream()
					.map(T->new Term(T.rsrc,rel,root))
					;
				})
			.collect(Collectors.toSet());
			}

	private static String resolvePrefix(final String uri) {
		if(uri.startsWith("obo:")) return "http://purl.obolibrary.org/obo/"+uri.substring(4);
		return uri;
		}

	private void instanceMainWithExit(final List<String> args) {
		Dataset dataset = null;
		Model model =null;
		boolean with_header=true;
        try {
        	final Set<Term> remains = new HashSet<>();
        	final Set<Term> processed = new LinkedHashSet<>();
			final Set<Term> exclude = new HashSet<>();
			final Set<Resource> exclude_rel = new HashSet<>();
        	int optind=0;
        	while(optind < args.size()) {
        		final String arg = args.get(optind);
        		if(arg.equals("--root") || arg.equals("-r")) {
        			++optind;
        			final String v= resolvePrefix(args.get(optind));
        			// "http://purl.obolibrary.org/obo/MONDO_0005267"
        			remains.add(new Term(ResourceFactory.createResource(v)));
        			}
				else if(arg.equals("--no-header")) {
					with_header = false;
					}
				else if(arg.equals("--exclude-relation")) {
        			++optind;
        			final String v= args.get(optind);
        			Arrays.stream(v.split("[] \t,;]"))
						.map(S->S.trim())
						.filter(S->!S.isEmpty())
						.map(L->resolvePrefix(L))
        				.map(L->ResourceFactory.createResource(L))
        				.forEach(R->exclude_rel.add(R));
    
        			}
        		else if(arg.equals("--roots") || arg.equals("-f")) {
        			++optind;
        			final String v= args.get(optind);
        			
        			Files.readAllLines(Paths.get(v))
        				.stream()
        				.filter(L->!(L.trim().isEmpty() || L.startsWith("#")))
						.map(L->resolvePrefix(L))
        				.map(L->ResourceFactory.createResource(L))
						.map(R->new Term(R))
        				.forEach(R->remains.add(R));
        			
        			}
				else if(arg.equals("--exclude") || arg.equals("-x")) {
        			++optind;
        			final String v= args.get(optind);
        			
        			Files.readAllLines(Paths.get(v))
        				.stream()
        				.filter(L->!(L.trim().isEmpty() || L.startsWith("#")))
						.map(L->resolvePrefix(L))
        				.map(L->ResourceFactory.createResource(L))
						.map(R->new Term(R))
        				.forEach(R->exclude.add(R));
        			
        			}
        		else if(arg.equals("--")) {
        			++optind;
        			break;
        			}
        		else  if(arg.startsWith("-")) {
        			System.err.println("Unknown option "+arg);
            		System.exit(-1);
        			}
        		else
        			{
        			break;
        			}
				++optind;
        		}
        	if(remains.isEmpty()) {
        		System.err.println("No root node defined");
        		System.exit(-1);
        		}
        	if(optind+1!=args.size()) {
        		System.err.println("Illegal Number of arguments");
        		System.exit(-1);
        		}
        	final String inputStr = args.get(optind);
        	final File inputFile = new File(inputStr);
        	if(!inputFile.exists()) {
        		System.err.println("File not found "+inputFile);
        		System.exit(-1);
        		}
        	else if(inputFile.isDirectory()) {
        		final File f1 = new File(inputFile,"prefixes.dat");
        		if(f1.exists() && f1.isFile()) {
        			dataset = TDB1Factory.createDataset(inputStr) ;
        			}
        		else
        			{
        			dataset = TDB2Factory.connectDataset(inputStr) ;
        			}
        		if(dataset==null) {
            		System.err.println("DataSet was not open "+inputFile);
            		System.exit(-1);
            		}
            	dataset.begin(ReadWrite.READ);
            	if(dataset.isEmpty()) {
            		System.err.println("WARN empty dataset "+inputFile);
            		}
            	
	        	
	        		{
	    			final Iterator<String> it = dataset.listNames(); 
	    			while(it.hasNext())
	    				{
	    				System.err.println("[INFO] name in dataset :"+it.next());
	    				}
	    			}
	    			
	    			{
	    			final Iterator<Resource> it = dataset.listModelNames(); 
	    			while(it.hasNext())
	    				{
	    				System.err.println("[INFO] model name in dataset :"+it.next());
	    				}
	    			}
	    			model = dataset.getDefaultModel();
	        		System.err.println("[INFO] model size "+model.size());
        		}
        	else {
        		System.err.println("[INFO]todo not a Dataset input");
        		System.exit(-1);
        	}
        	
        	if(model==null) {
        		System.err.println("Model was not open "+inputFile);
        		System.exit(-1);
        		}
			
		System.err.println("number of roots N="+remains.size());
		System.err.println(exclude_rel.toString());
		while(!remains.isEmpty()) {
			final Term r = remains.iterator().next();
			remains.remove(r);
			if(exclude.contains(r) ) {
				System.err.println("exclude <"+r+">  "+getLabel(model,r.rsrc)+" N="+remains.size());
				continue;
				}
			processed.add(r);

			System.err.println("current resource is <"+r+">  "+getLabel(model,r.rsrc)+" N="+remains.size());

			Set<Term> found = scanSubClassOf(model,r.rsrc);
			found.removeIf(T->T.relation!=null && exclude_rel.contains(T.relation));

			for(Term f:found) {
				System.err.println("[INFO]     got "+f+" "+getLabel(model, f.rsrc)+" for subClassOf "+r);
				}
			found.removeAll(processed);
			remains.addAll(found);
			
			found = sanSomeValuesFrom(model,r.rsrc);
			found.removeIf(T->T.relation!=null && exclude_rel.contains(T.relation));
			for(Term f:found) {
				System.err.println("[INFO]     got "+f+" "+getLabel(model, f.rsrc)+" for someValue of "+r);
				}
			found.removeAll(processed);
			remains.addAll(found);
			}
		if(with_header) {
			System.out.println("uri\tlabel\trelation\trelation_label\tparent\tparent_label");
			}
		for(Term r: processed) {
			System.out.print(r);
			System.out.print("\t");
			System.out.print(getLabel(model, r.rsrc));

			if(r.relation==null) {
				System.out.print("\t");
				System.out.print(".");
				System.out.print("\t");
				System.out.print(".");
				}
			else {
				System.out.print("\t");
				System.out.print(r.relation);
				System.out.print("\t");
				System.out.print(getLabel(model, r.relation));
				}
			
			if(r.parent==null) {
				System.out.print("\t");
				System.out.print(".");
				System.out.print("\t");
				System.out.print(".");
				}
			else {
				System.out.print("\t");
				System.out.print(r.parent);
				System.out.print("\t");
				System.out.print(getLabel(model, r.parent));
				}

			System.out.println();
			}
        }
    catch(Throwable err) {
        err.printStackTrace();
        System.exit(-1);
        }
     finally {
     	if(dataset!=null) try { dataset.commit(); } catch(Throwable err2) {}
     	if(dataset!=null) try { dataset.end(); } catch(Throwable err2) {}
     	if(dataset!=null) try { dataset.close(); } catch(Throwable err2) {}
     	if(dataset==null && model!=null) try { model.close(); } catch(Throwable err2) {}
     	}
	}
	
	public static void main(final String[] args) throws Throwable {
		new Minikit().instanceMainWithExit(Arrays.asList(args));
		}	
	}
