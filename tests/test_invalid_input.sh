#!/bin/sh

# Test trying to use invalid input dimensions and tile sizes.

set -eu
. "${0%/*}/util.sh"

encode_test 1x65 1 1

# Tile columns must be at least 256 luma samples wide and tile rows at least
# 64 high, counted in whole CTUs (H.265 Annex A).
encode_test 352x288 1 1 --tiles=4x4
encode_test 448x64 1 1 --tiles=2x1
encode_test 456x64 1 1 --tiles-width-split=320
encode_test 192x128 1 1 --tiles-height-split=u2
# Exactly at the limits; the last column has only 200 real pixels but
# 4 CTUs, which is allowed.
encode_test 456x128 1 0 --tiles-width-split=256 --tiles-height-split=64
encode_test 512x128 1 0 --tiles=2x2
