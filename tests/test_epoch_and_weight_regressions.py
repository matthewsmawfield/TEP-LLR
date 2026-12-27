from pathlib import Path
import importlib.util
import sys
import numpy as np
import pytest
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / 'scripts/steps'))
def load(stem):
    spec = importlib.util.spec_from_file_location(stem, ROOT / 'scripts/steps' / (stem + '.py'))
    module = importlib.util.module_from_spec(spec)
    sys.modules[stem] = module
    spec.loader.exec_module(module)
    return module

from scripts.utils.mini_epoch import decode_mini_utc
from scripts.utils.parse_de430 import parse_de430_file
from scripts.utils.parse_inpop_mini import parse_mini_file
from scripts.utils.hardware_weights import hardware_noise_scales
from astropy.time import Time

def test_mini_epoch_formats():
    assert decode_mini_utc('200604070626301234').isot.startswith('2006-04-07T06:26:30')
    assert decode_mini_utc('51201801231522131234').isot.startswith('2018-01-23T15:22:13')
    with pytest.raises(ValueError):decode_mini_utc('20180230152213')
    with pytest.raises(ValueError):decode_mini_utc('20060407062630',expected_year=2007)

def test_de430_preserves_fractional_day():
    df=parse_de430_file(ROOT/'data/raw/DE430_2014-2018_residuals.dat')
    assert len(df)==4597
    assert df.date_julian.iloc[0] == pytest.approx(2457108.1994907,abs=2e-7,rel=0)
    assert df.date_julian.iloc[:4].nunique()>1

def test_inpop_epoch_matches_independent_apollo_record():
    df=parse_mini_file(ROOT/'data/raw/INPOP19a_APO_residuals.txt','APO')
    expected=Time('2006-04-07T06:26:30',scale='utc').jd
    assert df.date_julian.iloc[0] == pytest.approx(expected,abs=1e-8,rel=0)

def test_hardware_scales_resolve_injected_noise_change():
    rng=np.random.default_rng(7);n=4000
    phase=rng.uniform(0,2*np.pi,n);X=np.column_stack([np.cos(phase),np.ones(n)])
    scales=np.repeat([.16,.02],n//2)
    y=np.einsum('ij,j->i',X,np.array([.005,.01]))+rng.normal(size=n)*scales
    jd=Time(np.repeat([1985.,2016.],n//2),format='decimalyear').jd
    sigma,groups,metadata=hardware_noise_scales(y,X,np.repeat('Grasse',n),jd)
    assert np.median(sigma[:n//2])/np.median(sigma[n//2:]) == pytest.approx(8,rel=.1)
    assert len(metadata)==2
    # A constant offset must not be interpreted as higher random noise.
    shifted=hardware_noise_scales(y+3,X,np.repeat('Grasse',n),jd)[0]
    np.testing.assert_allclose(sigma,shifted,rtol=1e-10)
