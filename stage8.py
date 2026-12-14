from math import isqrt
from runner import add,connection,prefix

def main():
    db=connection()
    for d in range(-61,86):
        if d==0 or d<0 and isqrt(-d)**2==-d:
            continue
        for first in range(1,641,32):
            add(db,f"norm-{d:+04}-{first:04}",prefix("norm","none",1.34,389)+[d,first,first+32,403,64])
    db.commit()

if __name__=="__main__":
    main()
