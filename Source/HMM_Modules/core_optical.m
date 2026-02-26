function v = core2_optical(v, P, a_em,a_seq,n) %#codegen
arguments
    v (4,1000) double
    P (4, 4) double
    a_em (2,4) double
    a_seq (1000,1) double
    n (1,1) double
end


 for t = 2:n    
    for k = 1:4
                  
                   
                  
                   v(k,t) = max(v(:,t-1) .* P(:,k) .* a_em(2-a_seq(t),k));%emission_function_hmm_visual_only(anomaly_sequence(t),k,parameters));
                       
    end

 end

end