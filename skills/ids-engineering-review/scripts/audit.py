"""Read-only inventory and cross-file screening. No extraction and no macros."""
import re,sys,hashlib,zipfile,stat,collections,json
from pathlib import Path,PurePosixPath
import cam

def scan(root):
    r=Path(root)
    if not r.is_dir() or r.is_symlink():raise ValueError('use a copy in a regular directory')
    out={'files':[],'alerts':[],'limitations':[],'layers':{},'nc':{},'gerber':{},'drill_reports':{}}
    alert=out['alerts'].append;limit=out['limitations'].append;byhash=collections.defaultdict(list)
    for p in sorted(r.rglob('*')):
        f=str(p.relative_to(r))
        if p.is_symlink():limit(f+' link ignored');continue
        if not p.is_file():continue
        item={'path':f,'bytes':p.stat().st_size}
        out['files'].append(item)
        try:
            with p.open('rb') as h:item['sha256']=hashlib.file_digest(h,'sha256').hexdigest() if hasattr(hashlib,'file_digest') else _sha(h)
            if not item['bytes']:alert(f+' empty');continue
            byhash[item['sha256']].append(f)
            if item['bytes']>128*1024**2:limit(f+' inventory only, large');continue
            if p.suffix.lower() in ('.zip','.docx','.xlsx','.xlsm','.docm','.pptx'):
                with zipfile.ZipFile(p) as z:
                    seen=set();total=0;ii=z.infolist()
                    item['members']=len(ii)
                    for i in ii:
                        n=i.filename.replace('\\','/');total+=i.file_size
                        if n.startswith('/') or '..' in PurePosixPath(n).parts or re.match(r'^[a-zA-Z]:',n) or stat.S_ISLNK(i.external_attr>>16):alert(f+' unsafe member '+n)
                        if n.casefold() in seen:alert(f+' duplicate member '+n)
                        seen.add(n.casefold())
                        if i.flag_bits&1 or n.lower().endswith(('.exe','.cmd','.sh','.command','.js','vbaproject.bin')):limit(f+' protected or active member '+n)
                    if total>512*1024**2 or len(ii)>8000 or total>item['bytes']*200:limit(f+' resource limits, no decompression')
                    elif not any(i.flag_bits&1 for i in ii):
                        bad=z.testzip()
                        if bad:alert(f+' CRC '+bad)
                    limit(f+' member contents require separate review')
                continue
            if p.suffix.lower()=='.pdf':
                try:
                    import fitz
                    with fitz.open(str(p)) as doc:
                        item['pages_pt']=[[round(pg.rect.width,2),round(pg.rect.height,2)] for pg in doc]
                        item['raster_counts']=[len(pg.get_images()) for pg in doc]
                except ImportError:limit(f+' use a PDF reader')
                continue
            data=p.read_bytes()
            if b'\0' in data[:1024]:limit(f+' binary');continue
            try:s=data.decode('utf-8-sig')
            except UnicodeError:s=data.decode('cp1251','replace')
            if re.search(r'[A-Za-z]:\\[^\n]+\\',s):alert(f+' contains local path')
            if '%FS' in s and '%MO' in s:
                meta,seg=cam.inspect(s);out['gerber'][f]=meta
                if meta['limitations']:limit(f+' '+str(meta['limitations']))
                if not meta['end']:alert(f+' missing M02')
                if meta['physical'] is not None:
                    key=str(meta['physical'])
                    if key in out['layers']:alert('duplicate physical order '+key)
                    out['layers'][key]=f
                if len(seg)<5000:
                    pairs=sorted(cam.parallels(seg),key=lambda t:-t[2])
                    meta['parallel_examples']=pairs[:8]
                else:limit(f+' skip parallel sample')
            elif s.lstrip().startswith('M48'):
                m=cam.drill(s);out['nc'][f]=m
                if m['limitations']:limit(f+' '+str(m['limitations']))
                if not m['end']:alert(f+' missing M30')
            elif p.suffix.lower()=='.drr':
                report=cam.drr(s);out['drill_reports'][f]=report
                if not report:limit(f+' unparsed drill report')
                total=re.search(r'(?im)^Totals\s+(\d+)',s)
                if total and sum(z['count'] for z in report.values())!=int(total[1]):alert(f+' total mismatch')
            elif p.suffix.lower()=='.ldp':
                for link in re.findall(r'DrillFile=([^|\r\n]+)',s):
                    if link not in {child.name for child in p.parent.iterdir()}:alert(f+' check exact file name '+link)
            else:item['automatic']='inventory only'
        except Exception as e:limit(f+' '+type(e).__name__)
    for ps in byhash.values():
        if len(ps)>1:alert('same content '+repr(ps))
    if not out['files']:limit('no files')
    if out['layers']:
        order=sorted(int(n) for n in out['layers'])
        if order!=list(range(1,1+len(order))):alert('physical layer order has gaps')
    if len(out['drill_reports'])==1 and out['nc']:
        rep=next(iter(out['drill_reports'].values()))
        out['tool_findings']=cam.match_tools(list(out['nc'].values()),rep)
        out['alerts']+=out['tool_findings']
    elif out['drill_reports'] or out['nc']:limit('match NC reports by revision and layer pairs')
    return out

def _sha(file):
    h=hashlib.sha256()
    for data in iter(lambda:file.read(1<<20),b''):h.update(data)
    return h.hexdigest()

if __name__=='__main__':
    print(json.dumps(scan(sys.argv[1]),ensure_ascii=False,indent=1))
