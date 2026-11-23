from pathlib import Path
import subprocess,json
root=Path(__file__).resolve().parents[1];out=root/'results/public_reads';counts={}
bcf='/mnt/d/Hospital-AMR-Genomic-Surveillance/work/linux-env/bin/bcftools'
for published in out.glob('*.callability.tsv'):
 sample=published.name.replace('.callability.tsv','')
 candidates=[p for p in (root/'work').glob('*/*/'+published.name) if p.read_bytes()==published.read_bytes() and (p.parent/'filtered.vcf.gz').exists()]
 assert candidates,sample
 source=max(candidates,key=lambda p:p.stat().st_mtime).parent/'filtered.vcf.gz'
 lines=subprocess.check_output([bcf,'query','-f','%CHROM\t%POS\t%REF\t%ALT\t%QUAL[\t%DP]\n',str(source)],text=True)
 (out/(sample+'.variants.tsv')).write_text('chrom\tposition\tref\talt\tqual\tdepth\n'+lines)
 counts[sample]=len(lines.splitlines())
(out/'variant_export.json').write_text(json.dumps({'scope':'Passing haploid sequence differences; no antifungal resistance annotation or clinical interpretation','variant_counts':counts},indent=2))
print(json.dumps(counts))
