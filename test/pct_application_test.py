import os
import pytest
import filecmp
import urllib.request
import numpy as np
import uproot
import itk
from itk import PCT as pct
from itk import RTK as rtk
from opengate.contrib.protonct.protonct import protonct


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


@pytest.fixture(scope="session")
def gate_root_files(tmp_path_factory):
    basetemp = tmp_path_factory.getbasetemp()
    protonct(
        basetemp, projections=1, protons_per_projection=1000, verbose=False, seed=1234
    )
    return basetemp / "PhaseSpaceIn.root", basetemp / "PhaseSpaceOut.root"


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
    gate_root_files,
    baseline_pairs_mhd,
    baseline_pairs_raw,
):
    phasespacein_root, phasespaceout_root = gate_root_files
    output = tmp_path / "pairs_test.mhd"
    pct.pctpairprotons(
        f"-i {phasespacein_root} -j {phasespaceout_root} -o {output} --plane-in -110 --plane-out 110 --psin PhaseSpaceIn --psout PhaseSpaceOut"
    )
    output0000 = tmp_path / "pairs_test0000.mhd"
    pairs_test = itk.array_from_image(itk.imread(output0000))
    pairs_baseline = itk.array_from_image(itk.imread(baseline_pairs_mhd))
    assert np.array_equal(pairs_test, pairs_baseline)


baseline_pairs_time_mhd = download_file_fixture(
    "272fef6bf0365cec0c5254ac0fb180aa274871fc90e4a304922a0fc85166990e827a4d7b369624e404b88a2393180f00ec3c7f77504bf316cc1ea4c0a03cc02f",
    "baseline_pairs_time.mhd",
)
baseline_pairs_time_raw = download_file_fixture(
    "d627d28fed44769070f4c1cd60dcf5335604ea42e2229fe59de7825b0b126511a1bf584c8d69bf33072578052823d5aa1199aa86101bb3dcf1b728f37bb6495d",
    "baseline_pairs_time.raw",
)


def test_pairprotons_application_store_time(
    tmp_path,
    gate_root_files,
    baseline_pairs_time_mhd,
    baseline_pairs_time_raw,
):
    phasespacein_root, phasespaceout_root = gate_root_files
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
    "de1c3a569f8cf0be2efac2992d14816dfb11906010d0806577ea450a999505a0e378bcdada441c63319a71bc33dcb419b0e98b81d24e64b9d73a2b8155506d79",
    "baseline_pairs_singlelut.raw",
)


def test_pairprotons_singlelut_application(
    tmp_path,
    gate_root_files,
    baseline_pairs_singlelut_mhd,
    baseline_pairs_singlelut_raw,
):
    phasespacein_root, phasespaceout_root = gate_root_files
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
    "9c7899ace6cbd386b4f876956d2b470a76afad2a17dc2f8bf5c46307280144f2b33b68bc46f3785cf9c029c876e76ed7866e2faf26097b964840c36922ed1fc7",
    "baseline_pairs_doublelut.raw",
)


def test_pairprotons_doublelut_application(
    tmp_path,
    gate_root_files,
    baseline_pairs_doublelut_mhd,
    baseline_pairs_doublelut_raw,
):
    phasespacein_root, phasespaceout_root = gate_root_files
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
    "a6f587deda9e659b26858f7f93a0fba51d5f8b98caba8a21d26951263693f79f3dad7dbe346f24222d566b9b40f6e02d0eb96633820f800a59bd1b4c3b16394e",
    "baseline_addnoise.root",
)


def test_addnoise_application(tmp_path, gate_root_files, baseline_addnoise):
    phasespacein_root, _ = gate_root_files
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
