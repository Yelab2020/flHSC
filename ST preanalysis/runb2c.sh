#!/bin/bash

opt=$(getopt -o n:i:o:h --long name:,path:,outdir:,source_image_path:,spaceranger_image_path:,print -- "$@" )
eval set -- "$opt"

while true
do
	case $1 in 
		-n|--name) shift; key=$1; shift ;;
		-i|--path) shift; path=$1; shift ;;
		-o|--outdir) shift; outdir=$1; shift ;;
		--source_image_path) shift; source_image_path=$1; shift ;;
		--spaceranger_image_path) shift; spaceranger_image_path=$1; shift ;;
		--)shift;break;;
		*)
		echo "Usage:"
		echo "===================================="
		echo "Neccessary Para:"
		echo "-i|--path : The space ranger output dir."
		echo "          : [eg]/path/to/spacer_out/test/outs/binned_outputs/square_002um/"
		echo "--source_image_path : The source tif image for bin2cell input"
		echo "                    :[eg]/path/to/VisiumHD/rawdata/ST-test/test.tif"
		echo "--spaceranger_image_path: The space ranger image path"
		echo "                        :[eg]/path/to/spacer_out/test/outs/spatial"
		echo "===================================="
		echo "Option Para:"
		echo "-n|--name : The prefix of your output file [defalt:key]"
		echo "-o|--outdir : The output dir of your results [defalt:the current directory]"
		echo "-"
		exit 1 ;;
esac
done

set -e

if [[ ! $path || ! $source_image_path || ! $spaceranger_image_path ]]
then
	echo "lack neccessary parameter !"
	exit 1
fi

#defalt para
current_dir=$(pwd)
key=${key:-b2c_res}
outdir=${outdir:-${current_dir}/result}

#START
printf "Start bin2cell running for sample:[ ${key} ]\n===============================================\n"

#run python bin2cell pipeline
b2c(){
python3 /work/wyd/src/ST/b2c.py  \
  --key $key \
  --path $path \
  --outdir $outdir \
  --source_image_path $source_image_path \
  --spaceranger_image_path $spaceranger_image_path
}

if [ ! -f ${outdir}/${key}_b2c.h5ad ]
then
	(b2c)
fi

#compare b2c and 8um cell type
b2c_compare(){
python3 /work/wyd/src/ST/b2c_compare.py \
  --key $key \
  --path $path \
  --outdir $outdir \
  --source_image_path $source_image_path \
  --spaceranger_image_path $spaceranger_image_path
}
#if [ ! -f ${outdir}/${key}_predictions_scatter_colored.pdf ]
if [ ! -f ${outdir}/${key}_b2c_bin_spatial_alpha_zoom.png ]
then
	(b2c_compare)
fi

#annotation cell MainType
MainType_anno(){
python3 /work/wyd/src/ST/MainType_anno.py \
  --key $key \
  --path $path \
  --outdir $outdir \
  --source_image_path $source_image_path \
  --spaceranger_image_path $spaceranger_image_path
}
if [ ! -f ${outdir}/${key}_b2c_bin_MainType_noHE_conf0.5.png ]
then
	printf "\n=====\nStart MainTpye annotation for sample:[ $key ]\n=====\n"
	(MainType_anno)
fi
printf "\n=====\nMainTpye annotation for sample:[ $key ] FINISH!\n=====\n"

