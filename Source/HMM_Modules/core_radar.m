function v = core2_radar(v, P,r_em,r_seq,n) %#codegen
arguments
    v (4,1000) double
    P (2, 2) double
    r_em (2,2) double
    r_seq (1000,1) double
    n (1,1) double
end


 for t = 2:n    
    for k = 1:2
                  
                   
                   v(k,t) = max(v(1:2,t-1) .* P(:,k) .* r_em(2-r_seq(t),k));
    

                       
    end

 end

end