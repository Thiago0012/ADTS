from native_cases import *
# Single-reference gas tests. Proposed diatomic + hydrogen triangles, not literature geometries.
cases={
 'HCN':([('C',0,0,0),('N',1.17,0,0),('H',.41,1.10,0)],1600),
 'SiH2O':([('Si',0,0,0),('O',1.57,0,0),('H',1.08,1.17,0),('H',-.78,-1.27,0)],360),
 'AlOH':([('Al',0,0,0),('O',1.68,0,0),('H',1.1,1.25,0)],360)}
if __name__=='__main__':
    for tag in sys.argv[1:] or cases:
        if not (raw/f'transfer/{tag}/data.json').exists():
            geom,cap=cases[tag]
            chain('transfer/'+tag,geom,cap)
