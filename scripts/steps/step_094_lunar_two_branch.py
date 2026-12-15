"""Matched angular-window comparison. Requires adjacent TEP-UCD and TEP checkouts."""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT.parent/'TEP-UCD/scripts/steps'))
import step_088_lunar_interior_bvp as old
import step_17_two_branch_response as master


def main():
    geometry = ROOT/'results/outputs/step_087_lunar_saturation_geometry.json'
    earth = ROOT.parent/'TEP-UCD/results/outputs/step_17_two_branch_response.json'
    reference = json.loads(earth.read_text())
    for module in (master, master.p):
        f = Path(module.__file__)
        if hashlib.sha256(f.read_bytes()).hexdigest() != reference['sha256'][f.name]:
            raise ValueError('Regenerate Step 17 with current solver')
    inputs = json.loads(geometry.read_text())
    radius = old.MOON_RADIUS_M
    ratio = radius/master.p.REARTH
    mass = inputs['derived_masses']['m_moon_kg']
    master.p.OPERATOR = 'two_branch'
    out = dict(scope='Static spherical Weber profile with regular centre. Matched angular grid and fractional shell range. No lunar clock observations.',
               physical_radius_ratio=ratio, cube_root_mass_ratio=(mass/inputs['derived_masses']['m_earth_kg'])**(1/3),
               geometric_radius_km=inputs['central_prediction']['R_T_moon_km'],
               arc_km=(master.D*ratio).tolist(), runs=[])
    for index in (1,4):
        er = reference['earth'][index]
        row, data = master.background(mass, radius, old.load_weber_profile(),
                                      er['nodes'], er['outer_radii'])
        row.update(master.project(data,row['centroid_step14_km'],er['lmax'],er['shells'],radius))
        row['centroid_depth_km'] = radius/1000-row['centroid_integral_km']
        row['shell_ratio'] = row['shell']['exponential_km']/er['shell']['exponential_km']
        row['volume_ratio'] = row['volume']['exponential_km']/er['volume']['exponential_km']
        print(row['centroid_integral_km'],row['centroid_depth_km'],row['central_over_equilibrium'],
              row['shell']['exponential_km'],row['volume']['exponential_km'],row['shell_ratio'],row['volume_ratio'])
        out['runs'].append(row)
    if max(x['residual'] for x in out['runs']) > 1e-9 or abs(out['runs'][0]['shell_ratio']-out['runs'][1]['shell_ratio']) > .001:
        raise ArithmeticError('Check lunar convergence')
    files = [Path(__file__),Path(old.__file__),ROOT/'data/lunar/weber_2011_lunar_interior.csv',geometry,earth]
    out['sha256'] = {f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    (ROOT/'results/outputs/step_094_lunar_two_branch.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
