double minmod(double a, double b){
    if (a*b <= 0.0){
        return 0.0;
    }
    if(a < 0.0){
        if(b > a){
            return b;
        }
        else{
            return a;
        }
    }
    if(a > 0.0){
        if(b > a){
            return a;
        }
        else{
            return b;
        }
    }
}