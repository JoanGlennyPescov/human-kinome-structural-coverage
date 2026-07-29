import time
import logging
import requests
from pathlib import Path

ROOT        = Path(__file__).resolve().parent.parent
DATA_RAW    = ROOT / "data" / "raw"
DATA_PROC   = ROOT / "data" / "processed"
RESULTS_TBL = ROOT / "results" / "tables"
RESULTS_FIG = ROOT / "results" / "figures"

for _p in [DATA_RAW, DATA_PROC, RESULTS_TBL, RESULTS_FIG]:
    _p.mkdir(parents=True, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s  %(levelname)-8s  %(message)s",
    datefmt="%H:%M:%S",
)
log = logging.getLogger(__name__)


def get_json(url, params=None, retries=3, backoff=2.0, delay=0.25):
    headers = {"Accept": "application/json"}
    for attempt in range(1, retries + 1):
        try:
            r = requests.get(url, params=params, headers=headers, timeout=30)
            r.raise_for_status()
            time.sleep(delay)
            return r.json()
        except requests.HTTPError:
            log.warning("HTTP %s on %s (attempt %d/%d)",
                        r.status_code, url, attempt, retries)
            if r.status_code == 429:
                time.sleep(backoff * attempt)
        except Exception as e:
            log.warning("Error fetching %s: %s (attempt %d/%d)", url, e, attempt, retries)
            time.sleep(backoff * attempt)
    log.error("Gave up after %d retries: %s", retries, url)
    return None


def get_text(url, params=None, retries=3, backoff=2.0, delay=0.25):
    headers = {"Accept": "text/plain"}
    for attempt in range(1, retries + 1):
        try:
            r = requests.get(url, params=params, headers=headers, timeout=30)
            r.raise_for_status()
            time.sleep(delay)
            return r.text
        except Exception as e:
            log.warning("Error fetching %s: %s (attempt %d/%d)", url, e, attempt, retries)
            time.sleep(backoff * attempt)
    return None
