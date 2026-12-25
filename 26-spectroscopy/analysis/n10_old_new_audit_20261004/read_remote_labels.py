import os,json,struct,re,hashlib,sys,math,glob
roots=[
 '/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10scale_f7e1013_merge/mergedcache',
 '/nfs/work/researcher/fuzzy_sphere_o5_paper_scale_20260829/results/fitzpatrick_continuation_20260904/n10fine_f7e1013_retry_afb7f7c6d15f58d8_00p/cache']
paths=[p for root in roots for p in glob.glob(root+'/nm10_q1p0_q2p0_pp0_ryp1_*.fitzec')]
assert len(paths)==2,paths
result=[]
for path in paths:
    before=os.stat(path)
    marker=open(path+'.complete.sha256',encoding='utf-8').read()
    with open(path,'rb') as f:
        assert f.read(10)==b'O5FITZEC1\n'
        length=struct.unpack('<Q',f.read(8))[0]
        assert 0<length<=1024*1024
        raw=f.read(length);header=raw.decode('utf-8')
        def integer(key):
            vals=set(re.findall(r'^'+re.escape(key)+r' = ([0-9]+)$',header,re.M))
            assert len(vals)==1,(key,vals)
            return int(next(iter(vals)))
        def string(key):
            vals=re.findall(r'^'+re.escape(key)+r' = "([^"\n]+)"$',header,re.M)
            assert len(vals)==1,(key,vals)
            return vals[0]
        dim=integer('basis_dimension');count=integer('state_count')
        amplitude=string('amplitude_type');itemsize={'Float64':8,'ComplexF64':16}[amplitude]
        assert integer('nf')==6 and integer('ne')==10 and integer('nm')==10
        assert integer('endian_bom')==67305985 and sys.byteorder=='little'
        stride=56+dim*itemsize
        offset=before.st_size-count*stride
        assert offset>f.tell() and (offset-f.tell())%24==0
        digest=hashlib.sha256(raw);levels=[]
        for index in range(count):
            f.seek(offset+index*stride)
            record=f.read(56);assert len(record)==56;digest.update(record)
            values=struct.unpack('<q6d',record)
            row=dict(zip(('ell','energy','l2','c2','h_residual','l2_residual','c2_residual'),values))
            assert all(math.isfinite(v) for v in values)
            assert 0<=row['ell']<=100
            row['index_one_based']=index+1;levels.append(row)
        assert f.tell()+dim*itemsize==before.st_size
    after=os.stat(path)
    assert (before.st_size,before.st_mtime_ns)==(after.st_size,after.st_mtime_ns)
    parts=marker.split();assert len(parts)==3 and int(parts[1])==before.st_size
    assert path.endswith('_'+parts[2]+'.fitzec')
    result.append(dict(path=path,file_bytes=before.st_size,header_toml=header,
        header_sha256=hashlib.sha256(raw).hexdigest(),completion_marker=marker,
        completion_marker_sha256=hashlib.sha256(marker.encode()).hexdigest(),
        first_state_offset=offset,state_stride_bytes=stride,bytes_read_from_cache=18+length+56*count,
        extraction_sha256=digest.hexdigest(),levels=levels,
        integrity_scope='header/label bytes extracted; completion marker and size checked; full multi-GB payload hash not recomputed; vectors not read'))
print(json.dumps(result,indent=2))
