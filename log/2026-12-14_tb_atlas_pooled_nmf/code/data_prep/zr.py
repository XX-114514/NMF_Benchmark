import zarr, numpy as np
V1='<PANCANCER_ROOT>/analysis_ready_v1/pancancer_analysis_ready_v1.zarr'
CORE='<PANCANCER_ROOT>/Project_v3/annotation_rebuild/20260923_core_anndata_zarr_v1/objects/pancancer_core_fullgene_v1.zarr'
def arr(root,path): return zarr.open_array(f'{root}/{path}',mode='r',zarr_format=2)[:]
def cat(root,name):
    import os
    p=f'{root}/obs/{name}'
    if os.path.exists(p+'/codes'):
        c=arr(root,f'obs/{name}/codes'); k=np.array([str(x) for x in arr(root,f'obs/{name}/categories')],dtype=object); return c,k
    return arr(root,f'obs/{name}'),None
def strs(root,name):
    c,k=cat(root,name)
    if k is None: return np.array([str(x) for x in c],dtype=object)
    return k[c]
