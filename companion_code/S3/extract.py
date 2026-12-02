"""Extract ACKR3 counts and library sizes directly from the two GEO author deposits."""
import argparse
import gzip
import hashlib
import json
import tempfile
import zlib
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def read_smc(mat, meta):
    a = pd.read_csv(meta, sep='\t').set_index('Index', verify_integrity=True)
    with gzip.open(mat, 'rb') as f:
        cells = f.readline().decode().rstrip().split('\t')[1:]
        assert len(set(cells)) == len(cells) and set(cells) == set(a.index)
        a = a.loc[cells].copy()
        total = np.zeros(len(a), np.int64)
        target = None
        for line in f:
            gene, raw = line.split(b'\t', 1)
            v = np.fromstring(raw, dtype=np.int64, sep='\t')
            assert len(v) == len(total) and v.min() >= 0
            total += v
            if gene == b'ACKR3':
                assert target is None
                target = v.copy()
    assert target is not None
    a['lineage'] = np.select([a.Cell_subtype.isin(['Tip-like ECs','Stalk-like ECs','Lymphatic ECs','Proliferative ECs']), a.Cell_subtype.isin(['Myofibroblasts','Stromal 1','Stromal 2','Stromal 3'])], ['endothelial','fibroblast'], default='other')
    a['ACKR3'], a['depth'], a['chemistry'] = target, total, 'SMC'
    a = a.rename(columns={'Patient':'patient','Class':'tissue','Cell_subtype':'subtype','Sample':'sample'})
    return a, a.groupby('patient').tissue.nunique().eq(2).sum()

def array_blocks(ds, source, scratch):
    # The GEO file uses shuffled, deflated HDF5 chunks of up to 4 GiB after decompression.
    props = ds.id.get_create_plist()
    assert [props.get_filter(i)[0] for i in range(props.get_nfilters())] == [2,1]
    chunk = ds.chunks[0]
    for start in range(0,len(ds),chunk):
        info = ds.id.get_chunk_info_by_coord((start,))
        assert info.filter_mask == 0
        with tempfile.TemporaryFile(dir=scratch) as temp, source.open('rb') as stream:
            stream.seek(info.byte_offset)
            remaining = info.size
            dec = zlib.decompressobj()
            while remaining:
                packed = stream.read(min(remaining, 2**20))
                assert packed
                remaining -= len(packed)
                while packed:
                    temp.write(dec.decompress(packed, 8*2**20))
                    packed = dec.unconsumed_tail
            temp.write(dec.flush())
            temp.flush()
            assert dec.eof and temp.tell() == chunk*ds.dtype.itemsize
            planes = np.memmap(temp, dtype='uint8', mode='r', shape=(ds.dtype.itemsize,chunk))
            valid = min(chunk,len(ds)-start)
            for lo in range(0,valid,500000):
                hi = min(valid,lo+500000)
                values = np.ascontiguousarray(planes[:,lo:hi].T).view(ds.dtype).ravel()
                yield start+lo, values
            del planes

def read_pelka(matrix,meta,clusters,scratch):
    a = pd.read_csv(meta,usecols=['cellID','PID','PROCESSING_TYPE','SINGLECELL_TYPE','SPECIMEN_TYPE']).set_index('cellID',verify_integrity=True)
    b = pd.read_csv(clusters).set_index('sampleID',verify_integrity=True)
    assert set(a.index)==set(b.index)
    a = a.join(b)
    with h5py.File(matrix) as f:
        m = f['matrix']
        bar = m['barcodes'].asstr()[:]
        assert len(set(bar))==len(bar) and set(bar)==set(a.index)
        a = a.loc[bar].copy()
        gene, = np.flatnonzero(m['features/name'].asstr()[:]=='ACKR3')
        ptr = m['indptr'][:].astype(np.int64)
        assert len(ptr)==len(a)+1 and ptr[0]==0 and ptr[-1]==len(m['data']) and np.all(np.diff(ptr)>0)
        hits = []
        for lo,indices in array_blocks(m['indices'],matrix,scratch):
            hits.extend((lo+np.flatnonzero(indices==gene)).tolist())
        hits = np.asarray(hits,dtype=np.int64)
        depth = np.zeros(len(a),dtype=np.int64)
        target = np.zeros_like(depth)
        for lo,values in array_blocks(m['data'],matrix,scratch):
            assert np.isfinite(values).all() and (values>=0).all() and np.equal(values,np.floor(values)).all()
            hi = lo+len(values)
            first = int(np.searchsorted(ptr,lo,side='right')-1)
            cut = ptr[first+1:np.searchsorted(ptr,hi,side='left')]
            sums = np.add.reduceat(values, np.r_[0,cut-lo].astype(np.int64))
            depth[first:first+len(sums)] += sums.astype(np.int64)
            span = hits[np.searchsorted(hits,lo):np.searchsorted(hits,hi)]
            np.add.at(target,np.searchsorted(ptr,span,side='right')-1,values[span-lo].astype(np.int64))
    a['depth'],a['ACKR3'] = depth,target
    a['lineage'] = a.clMidwayPr.map({'Endo':'endothelial','Fibro':'fibroblast'}).fillna('other')
    a['tissue'] = a.SPECIMEN_TYPE.map({'T':'Tumor','N':'Normal'})
    a = a.loc[a.PROCESSING_TYPE.eq('unsorted')].rename(columns={'PID':'patient','SINGLECELL_TYPE':'chemistry','cl295v11SubFull':'subtype','batchID':'sample'})
    assert a.tissue.notna().all()
    pairs = a.groupby(['patient','chemistry']).tissue.nunique()
    return a, pairs[pairs==2].index.get_level_values('patient').nunique()

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('cohort',choices=['GSE132465','GSE178341'])
    ap.add_argument('source',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--scratch',type=Path)
    arg=ap.parse_args()
    paths={}
    for pattern in (['*raw_UMI_count_matrix.txt.gz','*cell_annotation.txt.gz'] if arg.cohort=='GSE132465' else ['*submit.h5','*submit_metatables.csv.gz','*submit_cluster.csv.gz']):
        f,=arg.source.glob(pattern)
        paths[f.name]=f
    arg.out.mkdir(parents=True,exist_ok=True)
    extraction = read_smc(*paths.values()) if arg.cohort=='GSE132465' else read_pelka(*paths.values(),arg.scratch)
    df, pairs = extraction
    out=df.loc[df.lineage.isin(['endothelial','fibroblast']),['patient','sample','chemistry','tissue','lineage','subtype','depth','ACKR3']].copy()
    assert out.index.is_unique and out.notna().all().all() and (out.depth>=out.ACKR3).all() and (out.depth>0).all()
    out.index.name='cell'
    out.to_csv(arg.out/(arg.cohort+'_cells.csv.gz'),compression={'method':'gzip','mtime':0})
    log={'cohort':arg.cohort,'processed_cells_in_scope_before_lineage_restriction':len(df),'matched_patients_before_lineage_restriction':int(pairs),'lineage_cells':len(out),'inputs':{n:sha(f) for n,f in paths.items()}}
    (arg.out/(arg.cohort+'_source.json')).write_text(json.dumps(log,indent=2),encoding='utf-8')
    print(log,flush=True)
if __name__=='__main__':
    main()
