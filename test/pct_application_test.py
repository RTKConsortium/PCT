import os
import pytest
import filecmp
import urllib.request
import numpy as np
import uproot
import itk
from itk import PCT as pct
from itk import RTK as rtk


def download_file_fixture(file_hash, filename):

    @pytest.fixture(scope="session")
    def fixture(tmp_path_factory):
        path = tmp_path_factory.getbasetemp() / filename
        url = (
            f"https://data.kitware.com/api/v1/file/hashsum/sha512/{file_hash}/download"
        )
        with urllib.request.urlopen(url) as response, open(path, "wb") as out_file:
            out_file.write(response.read())
        return path

    return fixture


phasespacein_root = download_file_fixture(
    "0f7e8c372b3f0c85ddce3ae192f6542cc291c09ce9710f3702c737fa84aa004f93293553eb824c3ac504b8f8eee7a7d4e03f1370a27aeed78fe249531c3efdda",
    "PhaseSpaceIn.root",
)
phasespaceout_root = download_file_fixture(
    "452a608c8a1804409c8e21ce13ca2acfd4fa442452c59383f4d42fc88af6881b02d70bf25cdf0bfba688434e5a40b92df0a36b805fb138a8a876565b5b9fc9d6",
    "PhaseSpaceOut.root",
)
baseline_pairs_mhd = download_file_fixture(
    "c7ea159fbe85a6eb7f2fa42d2e27d5c156ea606f5e79d72f3b9be54bbc51c1093914bb2b443a4e201cc33e527ee58f4392b0317b51bebeccb28e891400b15b39",
    "pairs0000.mhd",
)
baseline_pairs_raw = download_file_fixture(
    "da45e09134e21bd1daebd0e735d13ed745d6a13c15a0fdc6bc5cf3274f8df7d79c0b8810bc88db43da4980ecc768b3145dab275fe8ad3e144a904754c0a2531e",
    "pairs0000.raw",
)


def test_pairprotons_application(
    tmp_path,
    phasespacein_root,
    phasespaceout_root,
    baseline_pairs_mhd,
    baseline_pairs_raw,
):
    output = tmp_path / "pairs_test.mhd"
    pct.pctpairprotons(
        f"-i {phasespacein_root} -j {phasespaceout_root} -o {output} --plane-in -110 --plane-out 110 --psin PhaseSpaceIn --psout PhaseSpaceOut"
    )
    output0000 = tmp_path / "pairs_test0000.mhd"
    pairs_test = itk.array_from_image(itk.imread(output0000))
    pairs_baseline = itk.array_from_image(itk.imread(baseline_pairs_mhd))
    assert np.array_equal(pairs_test, pairs_baseline)


baseline_pairs_time_mhd = download_file_fixture(
    "dfe2e511b30eb9ab6c5222d2c450f1ac374de269ae0b6766c0f9fa2bf1dc4dc04291990c8da1d718b140b5c5de4fccf8eb533836beaaeb0745b62f443e3c5eb2",
    "pairs_time0000.mhd",
)
baseline_pairs_time_raw = download_file_fixture(
    "c14ce5c2a15b2732dee8521b8a29f89e7ae70904cf3cac38900876e78c0280adb2a4b29e5266a319e3e43c10cdd702cd462416dfed795f52a85b50f1f8ff5e0b",
    "pairs_time0000.raw",
)


def test_pairprotons_application_store_time(
    tmp_path,
    phasespacein_root,
    phasespaceout_root,
    baseline_pairs_time_mhd,
    baseline_pairs_time_raw,
):
    output = tmp_path / "pairs_test.mhd"
    pct.pctpairprotons(
        f"-i {phasespacein_root} -j {phasespaceout_root} -o {output} --plane-in -110 --plane-out 110 --psin PhaseSpaceIn --psout PhaseSpaceOut --store-time"
    )
    output0000 = tmp_path / "pairs_test0000.mhd"
    pairs_test = itk.array_from_image(itk.imread(output0000))
    pairs_baseline = itk.array_from_image(itk.imread(baseline_pairs_time_mhd))
    assert np.array_equal(pairs_test, pairs_baseline)


def test_weplfit_application(tmp_path):
    output = tmp_path / "weplfit"
    pct.pctweplfit(
        f"-o {output} --path-type phantom_length -d 220 -e 200 -l 220 --seed 1234"
    )

    tof_to_wepl_fit = np.loadtxt(output / "tof_to_wepl_fit_deg3.txt")
    reference = np.array(
        [
            8507.18830081492,
            -38342.09213481464,
            58268.25904916112,
            -29633.875319259325,
        ]
    )
    assert np.allclose(tof_to_wepl_fit, reference)
    eloss_to_wepl_fit = np.loadtxt(output / "eloss_to_wepl_fit_deg3.txt")
    reference = np.array(
        [
            -5.4569381663242e-06,
            -0.003455118013641362,
            2.236667157315751,
            -0.1768424416075149,
        ]
    )
    assert np.allclose(eloss_to_wepl_fit, reference)


baseline_pairs_singlelut_mhd = download_file_fixture(
    "a1c4c18e9f0a058b6118441beaa929bcc67d789927e9eaec94a6c15a5920d3144abc618bc6c10d90720964cb40660cdb7c9cf1a40bee438d2d8dc37b12686698",
    "baseline_pairs_singlelut.mhd",
)
baseline_pairs_singlelut_raw = download_file_fixture(
    "6ea05c8a910b39d0e0e9ee008a2dae317b8fef7a39a5a58ff927350a9726f8b7cb6b8c8699a8cb48090762b2557428d03d306644b9fa5d57c4692ee345ca9114",
    "baseline_pairs_singlelut.raw",
)


def test_pairprotons_singlelut_application(
    tmp_path,
    phasespacein_root,
    phasespaceout_root,
    baseline_pairs_singlelut_mhd,
    baseline_pairs_singlelut_raw,
):
    output = tmp_path / "pairs_singlelut.mhd"

    coeffs_file = tmp_path / "coeffs.txt"
    np.savetxt(
        coeffs_file,
        [
            877450.9768826312,
            -9320632.166647742,
            42346598.21856138,
            -106686595.75643599,
            160995626.5121132,
            -145550126.78808653,
            73009616.38621964,
            -15679503.98234496,
        ],
    )

    pct.pctpairprotons(
        f"-i {phasespacein_root} -j {phasespaceout_root} -o {output} --plane-in -110 --plane-out 110 --psin PhaseSpaceIn --psout PhaseSpaceOut --fit {coeffs_file} --fit-kind tof --quadric 1 0 1 0 0 0 0 0 0 -10000 --angle 0"
    )

    output0000 = tmp_path / "pairs_singlelut0000.mhd"
    pairs_test = itk.array_from_image(itk.imread(output0000))
    pairs_baseline = itk.array_from_image(itk.imread(baseline_pairs_singlelut_mhd))
    assert np.array_equal(pairs_test, pairs_baseline)


def test_doublelut_application(tmp_path):
    output = tmp_path / "doublelut"
    pct.pctdoublelut(f"-o {output} -n 1000 --wepl-samples 10 -e 200 --seed 1234")

    tof_coeffs = np.loadtxt(output / "tof_coeffs_9.txt")
    tof_reference = np.array(
        [
            -1.304835138529633472e-19,
            1.356468922636278510e-16,
            -5.942720434270841880e-14,
            1.427297715745322610e-11,
            -2.045269455668975767e-09,
            1.780062155625161403e-07,
            -9.118495781246014652e-06,
            2.525195871208434648e-04,
            3.058213313702242298e-03,
            2.589942534059123773e-03,
        ]
    )
    assert np.allclose(tof_coeffs, tof_reference)

    vel_coeffs = np.loadtxt(output / "vel_coeffs_9.txt")
    vel_reference = np.array(
        [
            4.582905610876915593e-18,
            -4.742816184714826704e-15,
            2.062923179381136339e-12,
            -4.910573707663995126e-10,
            6.964091908878167104e-08,
            -5.995324018840303797e-06,
            3.031542041296401437e-04,
            -8.476856480304249125e-03,
            -4.918237198608615968e-02,
            1.696467164517849255e02,
        ]
    )
    assert np.allclose(vel_reference, vel_coeffs)


baseline_pairs_doublelut_mhd = download_file_fixture(
    "2214c3296b1974544bcc63083e32b5a52d2ffee8d1592b8e9268ee2e47f54f6b026eae2577624215e0a0a683f2d59ace02ee612c21fb94dd282b67e3a5208c79",
    "baseline_pairs_doublelut.mhd",
)
baseline_pairs_doublelut_raw = download_file_fixture(
    "ba6b64b8b41f7f2c3b596f3ea18fe886722607a5aa8a19b1a7a9f85df0f4fb435e7ffb21721766739c78c88bda53da60408383570ca3a63b6df138f42540a066",
    "baseline_pairs_doublelut.raw",
)


def test_pairprotons_doublelut_application(
    tmp_path,
    phasespacein_root,
    phasespaceout_root,
    baseline_pairs_doublelut_mhd,
    baseline_pairs_doublelut_raw,
):
    output = tmp_path / "pairs_doublelut.mhd"

    tof_coeffs = tmp_path / "tof_coeffs.txt"
    np.savetxt(
        tof_coeffs,
        [
            2.796830534907338879e-22,
            -1.788065254786836053e-19,
            4.591994205164617155e-17,
            -5.662289174905150623e-15,
            3.899965359778268460e-13,
            -4.224885502649042288e-12,
            4.745768765394230579e-09,
            2.432353352721748280e-06,
            5.889704508365986406e-03,
            -9.553979783485672557e-07,
        ],
    )
    vel_coeffs = tmp_path / "vel_coeffs.txt"
    np.savetxt(
        vel_coeffs,
        [
            -1.811548969775848679e-19,
            1.487181098408996225e-16,
            -5.245527890416944471e-14,
            1.021392695091731880e-11,
            -1.214073609154529679e-09,
            8.787192875077365930e-08,
            -4.584117446224705820e-06,
            -1.447480766127036390e-04,
            -1.423014493400832636e-01,
            1.697332540903398126e02,
        ],
    )

    pct.pctpairprotons(
        f"-i {phasespacein_root} -j {phasespaceout_root} -o {output} --plane-in -110 --plane-out 110 --psin PhaseSpaceIn --psout PhaseSpaceOut --lut-tof {tof_coeffs} --lut-vel {vel_coeffs} --quadric 1 0 1 0 0 0 0 0 0 -10000 --angle 0"
    )

    output0000 = tmp_path / "pairs_doublelut0000.mhd"
    pairs_test = itk.array_from_image(itk.imread(output0000))
    pairs_baseline = itk.array_from_image(itk.imread(baseline_pairs_doublelut_mhd))
    assert np.array_equal(pairs_test, pairs_baseline)


lomalinda_data = download_file_fixture(
    "fd8242eeddf2047f8e66ab357fb081df47e64c4e756358d3f15a9c7c7dfee32afa23a5873b5154226fa976e45c04b707356038e8474e9e4fc921332afdc43cd5",
    "projection_045.root",
)
baseline_lomalinda_mhd = download_file_fixture(
    "4a5439516da57ee7de5c482b2447ab43fa4eef318d97c667c6b6c8b959adaf9fc2a13ede4eb0ca3306eeedbf032bfb6f13cde79bb91b7e28676af987fe207f7f",
    "baseline_lomalinda0000.mhd",
)
baseline_lomalinda_raw = download_file_fixture(
    "bffdb9ff142eec5586509d575dc2c66b83689473bfb36a5c57299f91a5a46c2b032588e62647f528f550c4a13ec311f569582677a084f5c3f333412f25997a41",
    "baseline_lomalinda0000.raw",
)


@pytest.fixture(scope="session")
def test_lomalinda_application(
    tmp_path_factory, lomalinda_data, baseline_lomalinda_mhd, baseline_lomalinda_raw
):
    output = tmp_path_factory.getbasetemp() / "lomalinda.mhd"
    pct.pctlomalinda(
        f"-i {lomalinda_data} -o {output} --plane-in -167.2 --plane-out 167.2 --ps recoENTRY"
    )
    output0000 = str(output).replace(".", "0000.")
    test_lomalinda = itk.array_from_image(itk.imread(output0000))
    reference_lomalinda = itk.array_from_image(itk.imread(baseline_lomalinda_mhd))
    assert np.array_equal(test_lomalinda, reference_lomalinda)
    return output0000


baseline_addnoise = download_file_fixture(
    "768bca458ccfe961e717f82f86692eeb40a44b53569ebba49e32b7ee3863903a4fc315108dac48637e114ad36c4369f26535c2ba6c204fa3ceb853839f03d72e",
    "baseline_addnoise.root",
)


def test_addnoise_application(tmp_path, phasespacein_root, baseline_addnoise):
    output = tmp_path / "noise_test.root"
    tree = "PhaseSpaceIn"
    pct.pctaddnoise(
        f"-i {phasespacein_root} -o {output} --tree {tree} --material-budget .01 --tracker-distance 10 --translation -5 --noise-position 10 --noise-energy 10 --seed 1234"
    )
    root_test = uproot.open(output)[tree].arrays(library="np")
    root_baseline = uproot.open(baseline_addnoise)[tree].arrays(library="np")
    for k in root_baseline.keys():
        assert np.array_equal(root_test[k], root_baseline[k])


baseline_stoppingpower = download_file_fixture(
    "63271f0b6ea5ac8a259bc912e0d45ab74af953717ffe98412c953549eba49e1c1283c3efe6b2c1d565f13e7fac03ff0fa9bc84fbec7ebb1ea4b44859d34d682e",
    "baseline_stoppingpower.txt",
)


def test_stoppingpower_application(tmp_path, baseline_stoppingpower):
    output = tmp_path / "sp_test.txt"
    pct.pctstoppingpower(f"-o {output}")
    assert filecmp.cmp(output, baseline_stoppingpower)


def test_gradientdescent_application(
    tmp_path, baseline_pairs_mhd, baseline_pairs_raw, baseline_stoppingpower
):
    output = tmp_path / "gradient_descent"

    geometry = tmp_path / "geometry.xml"
    rtk.rtksimulatedgeometry(nproj=1, output=geometry)

    size = [110, 3, 110]
    size_arg = ",".join(map(str, size))

    number_of_iterations = 3

    pct.pctgradientdescent(
        f'-p {os.path.dirname(baseline_pairs_mhd)} -r "{os.path.basename(baseline_pairs_mhd)}" -o {output} --sp-fit {baseline_stoppingpower} -g {geometry} -n {number_of_iterations} -q energy --optimizer Adagrad --size {size_arg}'
    )

    # Roughly check that the output makes sense
    img_itk = itk.imread(
        os.path.join(output, f"iteration_{number_of_iterations}_subset_1.mhd")
    )
    img = itk.GetArrayFromImage(img_itk)
    assert np.all(img >= 0.0)
    assert img.shape == tuple(size)
