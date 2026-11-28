#!/usr/bin/env python




import scanpy as sc

adata_list = []





for pool_num in range(1, 193):
    if pool_num == 176:
        continue
    try:
        file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/Post_QC/adata{pool_num}.h5ad"
        adata = sc.read_h5ad(file_path)
        adata_list.append(adata)
        print(f"Loaded adata{pool_num}.h5ad")
    except Exception as e:
        print(f"Failed to load adata{pool_num}.h5ad: {e}")
    
merged_outer_adata = sc.concat(adata_list, join='outer')
print(f"concatdone")

merged_outer_adata.obs_names_make_unique()
merged_outer_adata.X=merged_outer_adata.layers["raw"].copy()

merged_outer_adata.write_h5ad("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/full_object/adata_new.h5ad")
print('done saving merged')





#adata_list = []



############## 

#for pool_num in range(1, 193):
#    if pool_num == 176:
#        continue
#    try:
#        file_path = f"/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/Pre_QC/adata{pool_num}.h5ad"
#        adata = sc.read_h5ad(file_path)
#        adata_list.append(adata)
#        print(f"Loaded adata{pool_num}.h5ad")
#    except Exception as e:
#       print(f"Failed to load adata{pool_num}.h5ad: {e}")
    
#merged_outer_adata = sc.concat(adata_list, join='outer')

#print(f"subset_done")
#merged_outer_adata.write_h5ad("/pasteur/helix/projects/LabExMI/singleCell/V3/scRNA_NS_IAV_COV/results/full_object/preqc.h5ad")
#print('done saving merged')
