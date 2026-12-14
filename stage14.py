from refine import pool
from runner import add,connection,prefix

def main():
    db=connection()
    pool("surd.bin",100,10**17,550,547)
    for i in range(1500):
        add(db,f"surd-sample-{i:04}",prefix("surd","surd.bin",1.32,503)+
            [9943140071+423998383*i,12000,1+i%2])
    for i in range(2,2000002,4000):
        add(db,f"surd-integer-{i:07}",prefix("surd","none",1.32,503)+[i,4000,0])
    db.commit()

if __name__=="__main__":
    main()
