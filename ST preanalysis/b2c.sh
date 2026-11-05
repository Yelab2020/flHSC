#!/bin/bash

run_b2c=/work/wyd/src/ST/runb2c.sh
spacer_outdir=/work/wyd/VisiumHD/spacer_out
rawdata_dir=/work/wyd/VisiumHD/rawdata/ST-20250110-rawdata
b2c_res_dir=/work/wyd/VisiumHD/res_b2c

for i in $(ls -d $spacer_outdir/* )
do
	key=$(basename $i )
	{
	$run_b2c --path ${i}/outs/binned_outputs/square_002um/ \
		 --source_image_path ${i}/${key}.tif \
		 --spaceranger_image_path ${i}/outs/spatial \
		 --name ${key} \
		 --outdir ${b2c_res_dir}/${key}
	}
done
wait

#rawdata_dir=/work/wyd/VisiumHD/rawdata/ST-20250207-rawdata
#for i in $(ls -d ${spacer_outdir}/ST-20250207-spaceranger/* )
#do
#        key=$(basename $i )
#        {
#        $run_b2c --path ${i}/outs/binned_outputs/square_002um/ \
#                 --source_image_path ${i}/${key}.tif \
#                 --spaceranger_image_path ${i}/outs/spatial \
#                 --name ${key} \
#                 --outdir ${b2c_res_dir}/${key}
#        }&
#done

