"""Synthetic arithmetic check. No function accepts any input vector or path."""
import sys


def fixture():
    # Synthetic positive linear abundances (16,4,2) give log2 values (4,2,1).
    gbp5, dusp3, klf2 = 4, 2, 1
    difference = (gbp5 + dusp3) / 2 - klf2
    if difference != 2 or 2**difference != (16*4)**0.5/2:
        raise AssertionError('Synthetic Sweeney3 arithmetic failed')
    return {'status':'pass','input':'hardcoded artificial vector (4, 2, 1)', 'observed':difference,
            'expected':2, 'geometric_linear_ratio':4, 'scope':'synthetic_only'}


if __name__=='__main__':
    if len(sys.argv)!=1:
        raise SystemExit('Synthetic fixture accepts no arguments or files')
    print(fixture())
