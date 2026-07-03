#!/bin/bash

# 79%
# main_name="5PVY_1"
# specice="PVY"

# 高
# main_name="7Norovirus"
# specice="norovirus"
#高
# main_name="9HCV"
# specice="HCV"

# main_name="20HIV"
# specice="HIV"

# main_name="VZV"
# specice="VZV"

# main_name="HSV"
# specice="HSV"

main_name="SARS_CoV2"
specice="SARS_CoV2"

main_path="/hdd_data/gaoyun/poly/virus/data/"$main_name"/"

reference_path=$main_path"reference/"$specice"/"
genome_list_file=$reference_path"genome_list.txt"

out_ani_file=$reference_path"genome_ani_AllvsAll.txt"
fastANI --ql $genome_list_file --rl $genome_list_file -o $out_ani_file


