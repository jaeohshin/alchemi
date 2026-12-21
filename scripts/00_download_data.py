"""Download Alchemistry 2027 Antiviral Blind Challenge files from Hugging Face."""

from pathlib import Path
from huggingface_hub import hf_hub_download

REPO_ID = "openadmet/alchemistry-2027-antiviral-blind-challenge"
FILES = [
    "alchemistry-2027-challenge_TEST_BLINDED.csv",
    "alchemistry-2027-challenge_reference_complex.pdb",
]
OUT_DIR = Path("data/raw")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def main() -> None:
    for filename in FILES:
        local_path = hf_hub_download(
            repo_id=REPO_ID,
            repo_type="dataset",
            filename=filename,
            local_dir=str(OUT_DIR),
        )
        size = Path(local_path).stat().st_size
        print(f"Downloaded: {local_path} ({size:,} bytes)")


if __name__ == "__main__":
    main()

