"""Exercise the production LOG histogram with an excluded first site."""
import math
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import release_smoke as smoke


def main():
    repo = Path(__file__).resolve().parents[1]
    with TemporaryDirectory() as temp:
        work = Path(temp) / "log-histogram"
        smoke.copy_clean_tree(repo, work)
        smoke.configure_build(work, smoke.BuildConfig("log-histogram", gw=0, post=0, parallel=0))
        main_cpp = work / "src/main.cpp"
        smoke.replace_checked(main_cpp, r"^int main\(", "int simulation_main(")
        with main_cpp.open("a") as driver:
            driver.write("""
void histogramsLOG();
int main() {
    a = ad = eta_log = 1.;
    nbins = 2;
    f.assign(gridsize, 0.);
    fd.assign(gridsize, 1.);
    deltaN.resize(gridsize);
    f[0] = gridsize;  // Excluded. The other sites have log argument 2.
    histogramsLOG();
}
""")
        smoke.build(work)
        results = work / "results"
        results.mkdir(exist_ok=True)
        subprocess.run([work / "inflation_easy"], cwd=work, check=True)
        _, _, minimum, width = smoke.numeric_rows(results / "histogramtimesLOG.dat")[0]
        assert math.isclose(minimum, math.log(2), rel_tol=1e-6) and width == 1
        assert smoke.numeric_rows(results / "histogramLOG.dat") == [[0.], [1.]]


if __name__ == "__main__":
    main()
