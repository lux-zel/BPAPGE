# dependencies:
* Biopython
* psycopg2
* requests
* NCBI-blast+     (on path)

Om het programma te kunnen gebruiken moet je verbonden zijn met eduvpn hogeschool leiden. Run het programma vanuit `/src`. met het commando:

```sh
python3 main.py seq.fasta proteome.fasta
```

Isoformnamen uit de headers van het opgegeven proteoombestand worden samen met de UniProt-accession in `Isomeer` opgeslagen.
Het tweede argument is het proteoombestand dat als BLAST-database wordt gebruikt. BLASTX zoekt met een E-valuegrens van `1e-5` en maximaal vijf hits per query. De hits worden verrijkt met UniProt- en KEGG-annotaties, waaronder GO-termen en pathways, en opgeslagen in PostgreSQL.

Eiwitannotaties worden opgeslagen in `Eiwit`; de bijbehorende uitlijningen en BLAST-scores staan afzonderlijk in `BLAST_Result`. Elk BLAST-resultaat verwijst via `Eiwit_ID` naar het eiwit en bewaart ook de query-ID en uitlijningscoördinaten.
