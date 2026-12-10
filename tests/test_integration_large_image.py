# Opt-in: real-data regression guard for the loupe2py-side half of the
# downsampled-default / stitch_tiles() fix -- confirms cloupe_to_anndata() completes on
# a large capture area (previously a real crash: PIL.Image.open() re-loading
# the saved PNG trips its decompression-bomb guard at native resolution) and
# that the resulting image array is small. Not run by default (the ~7.6 GB
# .cloupe file isn't committed to this repo) -- set
# LOUPE2PY_LARGE_IMAGE_TEST_DIR to a directory containing cloupe_008um.cloupe
# to run it, e.g.:
#   LOUPE2PY_LARGE_IMAGE_TEST_DIR=/path/to/crc_dataset pytest tests/test_integration_large_image.py

import os

import pytest

test_dir = os.environ.get("LOUPE2PY_LARGE_IMAGE_TEST_DIR", "")
pytestmark = pytest.mark.skipif(
    not test_dir, reason="Set LOUPE2PY_LARGE_IMAGE_TEST_DIR to run the large-image integration test"
)


@pytest.fixture(scope="module")
def cloupe_file():
    path = os.path.join(test_dir, "cloupe_008um.cloupe")
    if not os.path.exists(path):
        pytest.skip(f"cloupe_008um.cloupe not found in {test_dir}")
    return path


def test_extraction_completes_with_a_small_embedded_image(tmp_path_factory, cloupe_file):
    from loupe2py import cloupe_to_anndata

    outdir = tmp_path_factory.mktemp("loupe2py_large_image")
    # Default um_per_px -- this is the point: cloupe_to_anndata() must not
    # require the caller to opt into a safe resolution.
    adata = cloupe_to_anndata(cloupe_file, outdir=str(outdir), keep_files=True)

    lib = adata.obs["library_id"].iloc[0]
    spatial = adata.uns["spatial"][lib]
    hires = spatial["images"]["hires"]

    # float32 in [0,1], see anndata_io.py -- 4 bytes/px x 3 channels. Native
    # resolution for this sample is 75250 x 48740 x 3 x 4 bytes ~= 44 GB;
    # anything in that range means the fix regressed.
    assert hires.nbytes < 1_000_000_000  # well under 1 GB

    sf = spatial["scalefactors"]
    assert sf["tissue_hires_scalef"] < 1.0
    assert sf["tissue_hires_scalef"] == sf["tissue_lowres_scalef"]
    assert sf["image_width_px"] == 75250
    assert sf["image_height_px"] == 48740
