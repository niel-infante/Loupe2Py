# Opt-in: real-data regression guard for the two crashes that motivated the
# downsampled-default / stitch_tiles() fix -- Pillow's decompression-bomb guard
# tripping on reload of a native-resolution reconstruction, and (downstream,
# in Loupe2R) R's png::readPNG() hitting its 30 GB double-precision vector
# memory limit. Not run by default (the ~7.6 GB .cloupe file isn't committed
# to this repo) -- set CLOUPE_EXTRACT_LARGE_IMAGE_TEST_DIR to a directory
# containing cloupe_008um.cloupe and binned_outputs/square_008um/ to run it,
# e.g.:
#   CLOUPE_EXTRACT_LARGE_IMAGE_TEST_DIR=/path/to/crc_dataset pytest cloupe_extract/tests/test_integration_large_image.py

import gzip
import json
import os

import pytest
from PIL import Image

test_dir = os.environ.get("CLOUPE_EXTRACT_LARGE_IMAGE_TEST_DIR", "")
pytestmark = pytest.mark.skipif(
    not test_dir, reason="Set CLOUPE_EXTRACT_LARGE_IMAGE_TEST_DIR to run the large-image integration test"
)


@pytest.fixture(scope="module")
def cloupe_file():
    path = os.path.join(test_dir, "cloupe_008um.cloupe")
    if not os.path.exists(path):
        pytest.skip(f"cloupe_008um.cloupe not found in {test_dir}")
    return path


@pytest.fixture(scope="module")
def official_scalefactors():
    path = os.path.join(test_dir, "binned_outputs", "square_008um", "spatial", "scalefactors_json.json")
    if not os.path.exists(path):
        pytest.skip(f"official scalefactors_json.json not found in {test_dir}")
    with open(path) as f:
        return json.load(f)


@pytest.fixture(scope="module")
def extracted(tmp_path_factory, cloupe_file):
    from cloupe_extract import extract_cloupe

    outdir = str(tmp_path_factory.mktemp("cloupe_extract_large_image"))
    extract_cloupe(cloupe_file, outdir, include_image=True)  # default um_per_px -- this is the point
    return outdir


def test_extraction_completes_and_produces_a_small_image(extracted):
    with open(os.path.join(extracted, "scalefactors_json.json")) as f:
        sf = json.load(f)

    img_path = os.path.join(extracted, "tissue_hires_image.png")
    assert os.path.exists(img_path)

    # Reloading with Pillow's decompression-bomb guard ACTIVE (not disabled)
    # is the direct reproduction of the crash this fix removes -- this call
    # would have raised PIL.Image.DecompressionBombError before the fix, on
    # this exact file, at the old native-resolution default.
    img = Image.open(img_path)
    img.load()
    w, h = img.size

    assert w * h < Image.MAX_IMAGE_PIXELS
    # Genuinely smaller than native (75250 x 48740 for this sample), not a
    # coincidentally-small crop.
    assert w < 75250 and h < 48740

    assert sf["image_width_px"] == 75250
    assert sf["image_height_px"] == 48740
    # No longer hardcoded to 1.0 now that real downsampling happened.
    assert sf["tissue_hires_scalef"] == pytest.approx(w / 75250, rel=1e-6)
    assert sf["tissue_hires_scalef"] < 1.0
    assert sf["tissue_lowres_scalef"] == sf["tissue_hires_scalef"]


def test_cross_checks_against_real_official_scale_factors(extracted, official_scalefactors):
    # Sanity check that the right file loaded and spot_diameter_fullres
    # (unaffected by this change) still matches official ground truth --
    # confirms the test is exercising the real sample, not a fluke.
    with open(os.path.join(extracted, "scalefactors_json.json")) as f:
        sf = json.load(f)
    assert sf["spot_diameter_fullres"] == pytest.approx(
        official_scalefactors["spot_diameter_fullres"], rel=1e-6
    )


def test_native_opt_out_reproduces_full_resolution(tmp_path_factory, cloupe_file):
    from cloupe_extract import extract_cloupe

    outdir = str(tmp_path_factory.mktemp("cloupe_extract_native"))
    extract_cloupe(cloupe_file, outdir, include_image=True, um_per_px=None)

    with open(os.path.join(outdir, "scalefactors_json.json")) as f:
        sf = json.load(f)
    assert sf["tissue_hires_scalef"] == 1.0
    assert sf["tissue_lowres_scalef"] == 1.0

    # Confirm the actual saved file is native-resolution -- don't load it
    # through Pillow's normal decompression-bomb-guarded path (that's
    # exactly the crash um_per_px=None deliberately opts back into); just
    # check the file's declared IHDR dimensions directly.
    with open(os.path.join(outdir, "tissue_hires_image.png"), "rb") as f:
        header = f.read(33)
    w = int.from_bytes(header[16:20], "big")
    h = int.from_bytes(header[20:24], "big")
    assert (w, h) == (75250, 48740)
