function v = core2(v, P,a_seq,r_seq,n,p_cep,p_aep,p_rep) %#codegen
arguments
    v (4,1000) double
    P (4, 4) double
    a_seq (1000,1) double
    r_seq (1000,1) double
    n (1,1) double
    p_cep (4,4) double
    p_aep (2,4) double
    p_rep (2,4) double
end


 for t = 2:n    
    for k = 1:4
                  
                    
                    emission_probability=0;
                    anomaly_value=a_seq(t);
                    radar_value=r_seq(t);
                    state=k;

                    if ~isnan(anomaly_value) && ~isnan(radar_value)  
    
                        emission_probability = p_cep([true, false,true,false] == anomaly_value & [true, true, false, false] == radar_value,state);
                    elseif ~isnan(anomaly_value) && isnan(radar_value)

                        emission_probability = p_aep(2-anomaly_value,state);

                    elseif isnan(anomaly_value) && ~isnan(radar_value)
                        emission_probability = p_rep(2-radar_value,state);

                    elseif isnan(anomaly_value) && isnan(radar_value)

                        emission_probability = 1;

                    end


                   v(k,t) = max(v(:,t-1) .* P(:,k) .* emission_probability);
                   
                  
                  

                       
    end

 end

end