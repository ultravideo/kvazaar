#!/bin/sh

# Test RDOQ, SAO, deblock and signhide and subme.

set -eu
. "${0%/*}/util.sh"

common_args='264x130 10 -p0 -r1 --threads=2 --wpp --owf=1 --rd=0'

valgrind_test $common_args --no-rdoq --no-deblock --no-sao --no-signhide --subme=1 --pu-depth-intra=2-3
valgrind_test $common_args --no-rdoq --no-signhide --subme=0
valgrind_test $common_args --rdoq --no-deblock --no-sao --subme=0
valgrind_test $common_args --vaq=8
valgrind_test $common_args --vaq=8 --bitrate 3500
valgrind_test $common_args --vaq=8 --rc-algorithm lambda --bitrate 3500
valgrind_test $common_args --vaq=8 --rc-algorithm oba --bitrate 3500

# Psycho-visual tools and tunings.
valgrind_test $common_args --rd=2 --psy-rd=1.5 --psy-rdoq=2
valgrind_test $common_args --rd=3 --psy-rd=1 --psy-rdoq=1 --transform-skip
valgrind_test $common_args --vaq=5 --vaq-mode=block
valgrind_test $common_args --tune=psnr
valgrind_test $common_args --tune=ssim --crf=30 --cutree-qg32
valgrind_test $common_args --tune=anim --crf=30
encode_test 264x130 1 1 --tune=foo
encode_test 264x130 1 1 --vaq-mode=foo
encode_test 264x130 1 1 --psy-rd=-1
