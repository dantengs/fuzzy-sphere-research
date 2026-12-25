"""Same-data, matched-size comparison; no extra eigenstate computations."""
import csv,json
import make_fig3_wide as m
def main():
    rows=m.read(m.OUT/'source_data_211_points.csv')
    m.WINDOWS['N5-10']=range(5,11)
    fits=[m.fit(rows,g,obs,'N5-10') for g in m.COMMON for obs in m.METHOD]
    m.write(m.OUT/'FSS_matched_N5_10.csv',fits)
    controls=[]
    for n in range(5,13):
        r=next(r for r in rows if int(r['N'])==n and r['is_gstar'].lower()=='true')
        grid=sorted([r for r in rows if int(r['N'])==n],key=lambda r:float(r['g']))
        bracket=next((a,b) for a,b in zip(grid,grid[1:]) if n**.5*float(a['m2_component'])>=3>=n**.5*float(b['m2_component']))
        a,b=bracket;ya=n**.5*float(a['m2_component']);yb=n**.5*float(b['m2_component'])
        crossing=float(a['g'])+(3-ya)*(float(b['g'])-float(a['g']))/(yb-ya)
        controls.append({'N':n,'gstar_spectral_matching':float(r['g']),
            'scaled_m2_at_gstar':n**.5*float(r['m2_component']),
            'g_at_scaled_m2_equal_3_linear_interpolation':crossing,
            'crossing_bracket_low':float(a['g']),'crossing_bracket_high':float(b['g']),
            'meaning':'y=3 crossing is descriptive interpolation, not the optimized spectral coupling'})
    m.write(m.OUT/'reference_y3_vs_gstar.csv',controls)
    print(json.dumps({'g090_matched_N5_10':[r for r in fits if r['g']==.9],'controls':controls},indent=2))
if __name__=='__main__':main()
