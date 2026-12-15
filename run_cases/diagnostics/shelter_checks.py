"""V6.1 geometry and drag-area checks shared by QC and event pairing."""
import math

FIELDS=('h_air','h_reference','phi_bulk','h0_half_bulk','h0_gradient','h0_phi05','h0_phi10','h0_phi15',
        'bulk_reliable','N_effective','N_sheltered','A_clear_m2','A_effective_m2','blocked_fraction')

BOUNDARY=('h_half_initial','h_air_start','h_air_force','air_max_jump_d','air_travel_d','air_weak_updates')
BUDGET=('air_J_swept','air_abs_J_remap','air_abs_J_folded','air_max_remap_error','air_max_exchange_error')
def validate(c,row,previous=None):
    if not all(math.isfinite(row[k]) for k in FIELDS):
        raise ValueError('Nonfinite V6.1 projection or bed diagnostic')
    eq=lambda a,b:math.isclose(a,b,rel_tol=1.e-9,abs_tol=1.e-13)
    s=c['shelter'];d=c['dm'];ref=c['saltation_zcut']-.5*d
    mode=c.get('air_boundary')
    base=ref+s['air_offset_dm']*d
    if bool(mode)!=('h_air_force' in row):raise ValueError('Boundary mode and output schema disagree')
    if mode:
        initial=row['h_half_initial'];h=row['h_air'];start=row['h_air_start']
        unsteady=c['wind_solver']=='unsteady'
        if mode not in ('fixed_p99','dynamic_half','dynamic_offset') or (
            mode=='dynamic_half' and s['air_offset_dm']!=0):raise ValueError('Unknown or inconsistent air boundary')
        expected={'fixed_p99':base,'dynamic_half':row['h0_half_bulk'],
                  'dynamic_offset':base+row['h0_half_bulk']-initial}[mode]
        if not (all(math.isfinite(row[k]) for k in BOUNDARY) and
            all(0<row[k]<c['Lz'] for k in ('h_half_initial','h_air_start','h_air_force','h_air'))
            and eq(h,expected) and 0<=row['air_max_jump_d']<=1 and
            row['air_max_jump_d']<=row['air_travel_d']+1.e-10 and
            abs(h-start)<=d*row['air_travel_d']+1.e-13 and
            abs(h-row['h_air_force'])<=d*row['air_max_jump_d']+1.e-13 and
            0<=row['air_weak_updates']<=row['wind_updates'] and
            (unsteady or eq(row['h_air_force'],h)) and
            (mode!='fixed_p99' or row['air_travel_d']==0)):
            raise ValueError('Air boundary feedback or force timing inconsistent')
        if previous is not None:
            if not eq(previous['h_air'],start) or previous['h_half_initial']!=initial:
                raise ValueError('Discontinuous window or reset half-bulk reference')
        elif not s.get('half_reference_override') and not eq(start,initial if mode=='dynamic_half' else base):
            raise ValueError('Wrong initial air boundary')
        if unsteady:
            remap=row['air_J_remap'];gross=row['air_abs_J_remap']
            if not (all(math.isfinite(row[k]) for k in BUDGET) and
                0<=row['air_max_remap_error']<=1e-12 and 0<=row['air_max_exchange_error']<=1.e-12+1.e-9*abs(row['air_J_grains'])
                and abs(remap-row['air_J_swept'])<=1.e-12 and gross>=0 and abs(remap)<=gross+1.e-14
                and row['air_abs_J_folded']>=0 and (row['air_travel_d']>0 or gross==0)):
                raise ValueError('Swept-volume or step impulse audit failed')
    elif not eq(row['h_air'],base) or not eq(row['h_air'],s['h_air']):
        raise ValueError('Inconsistent fixed air boundary')
    if not (eq(row['h_reference'],ref) and row['bulk_reliable'] in (0,1)
            and 0<row['phi_bulk']<=1 and 0<row['h0_phi15']<=row['h0_phi10']<=row['h0_phi05']<c['Lz']
            and 0<row['h0_half_bulk']<c['Lz'] and 0<row['h0_gradient']<c['Lz']):
        raise ValueError('Inconsistent V6.1 geometry or fixed air boundary')
    for threshold,name in ((.05,'h0_phi05'),(.1,'h0_phi10'),(.15,'h0_phi15')):
        if c['bed_model']['phi']==threshold and not eq(row['h0'],row[name]):
            raise ValueError('Wrong diagnostic h0')
    a,b=row['A_clear_m2'],row['A_effective_m2']
    n,m,k=row['N_exposed'],row['N_effective'],row['N_sheltered']
    if not (0<=b<=a and 0<=m<=n and n-m<=k<=n and 0<=row['N_partial']<=n
            and all(v==int(v) for v in (n,m,k)) and (a>0)==(n>0) and (b>0)==(m>0)
            and 0<=row['blocked_fraction']<=1 and eq(row['blocked_fraction'],1-b/a if a else 0)
            and (s['reach_dm']>0 or (k==0 and a==b))):
        raise ValueError('Inconsistent V6.1 projected area or count')
