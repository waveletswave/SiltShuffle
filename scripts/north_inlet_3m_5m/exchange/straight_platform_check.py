"""Check adjacent-cell flood and sediment balances against the parallel-channel solution.

Dimensionless half-platform x in [0, 1], prescribed constant flood rise r=1,
unit along-bank width, C_edge=1, and w_s/r=Lambda. The idealized flood has
time-independent concentration and increasing suspended mass in each cell.
Run: python straight_platform_check.py --out ./benchmark.csv
"""
import argparse
import csv
from pathlib import Path


def solve(cells, settling_ratio):
    dx = 1 / cells
    upstream_c = 1.
    water_residual = 0.
    sediment_residual = 0.
    errors = []
    area_mean = 0.
    total_settled = 0.
    total_suspended_storage_rate = 0.
    for i in range(cells):
        inflow = (cells - i) * dx
        outflow = (cells - i - 1) * dx
        water_storage_rate = dx
        incoming_load = inflow * upstream_c
        # First-order upwind cell concentration, accounting for floodwater storage,
        # settling at the bed and advection through the face towards the divide.
        concentration = incoming_load / (outflow + water_storage_rate + settling_ratio * dx)
        outgoing_load = outflow * concentration
        suspended_storage_rate = dx * concentration
        bed_gain = settling_ratio * dx * concentration
        water_residual = max(water_residual,abs(inflow-outflow-water_storage_rate))
        sediment_residual = max(sediment_residual,abs(
            incoming_load-outgoing_load-suspended_storage_rate-bed_gain))
        # Compare a finite-volume cell to the exact cell average of (1-x)^Lambda.
        exponent = settling_ratio + 1
        exact_cell = (inflow**exponent - outflow**exponent) / (dx * exponent)
        errors.append(abs(concentration-exact_cell))
        area_mean += dx * concentration
        total_settled += bed_gain
        total_suspended_storage_rate += suspended_storage_rate
        upstream_c = concentration
    total_water_residual = abs(1. - cells * dx)
    total_sediment_residual = abs(1.-total_settled-total_suspended_storage_rate)
    return dict(cells=cells,settling_ratio=settling_ratio,mean_concentration=area_mean,
                exact_mean_concentration=1/(settling_ratio+1),
                mean_absolute_concentration_error=sum(errors)*dx,
                max_absolute_concentration_error=max(errors),
                suspended_storage_fraction_of_load=total_suspended_storage_rate,
                bed_gain_fraction_of_load=total_settled,
                max_cell_water_residual=water_residual,max_cell_sediment_residual=sediment_residual,
                domain_water_residual=total_water_residual,domain_sediment_residual=total_sediment_residual)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=Path(__file__).with_name('straight_platform_check.csv'))
    args = p.parse_args()
    rows = []
    for ratio in (0.,1.,3.):
        previous = None
        for cells in (32,64,128,256):
            row = solve(cells,ratio)
            if max(row['max_cell_water_residual'],row['max_cell_sediment_residual'],
                   row['domain_water_residual'],row['domain_sediment_residual'])>1.e-12:
                raise ValueError(f"Budget failure at {cells} cells, ratio {ratio}.")
            if abs(row['exact_mean_concentration']-row['mean_concentration'])>1.e-12:
                raise ValueError('Failure to recover the analytical platform mean.')
            error = row['mean_absolute_concentration_error']
            if ratio == 0 and row['max_absolute_concentration_error']>1.e-12:
                raise ValueError("Uniform no-settling tracer failed.")
            if ratio and previous is not None and error>=previous:
                raise ValueError("Spatial profile did not converge with mesh refinement.")
            previous=error
            rows.append(row)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('Validated 12 analytic flood and settling cases.')
    for row in rows[-4:]:
        print(row['cells'], row['mean_absolute_concentration_error'], row['domain_sediment_residual'])

if __name__=='__main__':
    main()
