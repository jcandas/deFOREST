%%% fits a hidden markov model at a single pixel 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function pixel_labels = fit_hmm_on_single_subregion_pixel(y,x,parameters,subregion,methods)
% pixel labels is a vector with length equal to the number of total
% observations.
            combined_data = subregion;
            P = parameters.transition_matrix;

            anomaly_sequence = abs(squeeze(combined_data(y,x,:,1)));  
            radar_sequence = squeeze(combined_data(y,x,:,2)); 
            
            if(parameters.flag==3)
            both_nan_indices = isnan(anomaly_sequence) & isnan(radar_sequence); 
            anomaly_sequence = anomaly_sequence(~both_nan_indices);
            radar_sequence = radar_sequence(~both_nan_indices);
            end

            if(parameters.flag==1)
            nan_indices=isnan(anomaly_sequence);
            anomaly_sequence=anomaly_sequence(~nan_indices);
            end

            n=0;
            if(parameters.flag~=2)
            n = length(anomaly_sequence);
            else
            n=parameters.number_of_observation_days;
            end  
            
            if(n~=0)
            % Viterbi Algorithm ------------------------------------------------
            %if(parameters.flag~=2)
            v = NaN(4,1000);
            %else
            %v=NaN(4,1000);
            %end
            %Initialization step:
            if(parameters.flag==3)
            v(:,1) = parameters.initial_probabilities .* methods.emission_function(anomaly_sequence(1),radar_sequence(1),1:4,parameters);
            end
            if(parameters.flag==1)
            v(:,1) = parameters.initial_probabilities .* parameters.anomaly_emission_probabilities(2-anomaly_sequence(1),1:4);%emission_function_hmm_visual_only(anomaly_sequence(1),1:4,parameters);
            end
            if(parameters.flag==2)
            v(1:2,1) = parameters.initial_probabilities .* parameters.radar_emission_probabilities(2-radar_sequence(1),1:2); %emission_function_hmm_radar_only(radar_sequence(1),1:2,parameters);
            end
            %Induction step:
            %h_em=methods.emission_function;
            if(parameters.flag==3)
            a_seq=anomaly_sequence;
            r_seq=radar_sequence;
            
            b=size(a_seq);
            a_seq=[a_seq',zeros(1,1000-b(1))]';
            b=size(r_seq);
            r_seq=[r_seq',zeros(1,1000-b(1))]';
            
            p_cep=parameters.combined_emission_probabilities;
            p_aep=parameters.anomaly_emission_probabilities;
            p_rep=parameters.radar_emission_probabilities;
            
            
            
            %v=core(v,P,h_em,a_em,r_em,a_seq,r_seq,parameters,n);
            v=core_mex(v,P,a_seq,r_seq,n,p_cep,p_aep,p_rep);
            %v=core3_hybrid(v, P, a_em,r_em,a_seq,r_seq,n,parameters);
            end



            if(parameters.flag==2)
            r_em=parameters.radar_emission_probabilities;
            r_seq=radar_sequence;
            
            b=size(r_seq);
            r_seq=[r_seq',zeros(1,1000-b(1))]';
            
            v=core_radar_mex(v, P,r_em,r_seq,n);
            end


            if(parameters.flag==1)
            a_em=parameters.anomaly_emission_probabilities;
            a_seq=anomaly_sequence;
            
            b=size(a_seq);
            a_seq=[a_seq',zeros(1,1000-b(1))]';
            
            v=core_optical_mex(v, P,a_em,a_seq,n);
            end
            
            if(parameters.flag==2)
                v=v(1:2,:);
            end
            %Extract Sequence:
            %disp('ddd');
            pixel_labels = nan(n,1); % this will label 1 = normal, 2 = cloud, 3 = anomaly
            
            [~,pixel_labels(n)] = max(v(:,n));

            for t = (n-1):(-1):1

                [~,pixel_labels(t)] = max(v(:,t) .* P(:,pixel_labels(t+1))); 
            end
            if(parameters.flag==3)
            pixel_labels(pixel_labels == 3) = 2; % cloud
            pixel_labels(pixel_labels == 4) = 3; % deforestation     
            
            vec_holder=nan(length(both_nan_indices),1);
            vec_holder(~both_nan_indices)=pixel_labels;
            pixel_labels=vec_holder;
            end

            if(parameters.flag==1)
            vec_holder=nan(length(nan_indices),1);
            vec_holder(~nan_indices)=pixel_labels;
            pixel_labels=vec_holder;
            end

            else
            pixel_labels=nan(length(nan_indices),1);
            end
            
end

            

