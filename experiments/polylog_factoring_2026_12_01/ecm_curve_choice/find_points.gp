search_points() = {
  my(count = 0, seen = List());
  for(v = 2, 120,
    for(u = 1, v-1,
      if(gcd(u,v) > 1, next);
      my(g = v/u, e = (g-1/g)/2, key = min(e,1/e));
      if(setsearch(Set(seen),key), next);
      listput(seen,key);
      my(h = numerator(e), k = denominator(e));
      my(points = hyperellratpoints((1+x^2)*(k^4+h^4*x^2),15000));
      for(i = 1, #points,
        my(t = abs(points[i][1]), w);
        if(!t || t*e == 1, next);
        if(!issquare((1+t^2)/(1+e^4*t^2), &w), error("invalid Edwards point"));
        print(g," ",e," ",t," ",abs(w));
        count++;
        if(count == 12, return());
        break;
      );
    );
  );
}
search_points()
