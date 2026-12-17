from campaign import *
if __name__=='__main__':
    for n in ('TSplus','TSminus','TSstable','TSmix','rot','TShold'):
        run('G1/'+n,n,'OPTTS',90)
