function randpkloc = rand_matrix_Scrambled(pklocs, output, seconds_per_frame)

num_scrambles = 100; % Number of times to scramble the data
min_std_dev = zeros(num_scrambles, 1); % Array to store the minimum standard deviations for each scramble

randpkloc = zeros(size(pklocs,1),size(pklocs,2)); % Scrambled matrix with the same size as the original matrix

meanperiod_scrambled = NaN(num_scrambles,size(pklocs,2));
deviation_scrambled = NaN(num_scrambles,size(pklocs,2));
CV_scrambled = NaN(num_scrambles, size(pklocs, 2));

%fprintf('Original data: %d ROIs with >= 4 peaks\n', sum(sum(pklocs) >= 4)); %Debugging output: Number of active cells

for scramble_num = 1:num_scrambles
    %random arrangement of frames:
    for roi=1 : size(pklocs,2)
        randframe = randperm(size(pklocs,1));
        for frame=1 : size(pklocs,1)
           randpkloc(frame, roi) = pklocs(randframe(frame), roi);
        end
        %fprintf('Scramble %d: %d ROIs had >= 4 peaks\n', scramble_num, sum(arrayfun(@(r) sum(randpkloc(:,r)) >= 4, 1:size(randpkloc,2)))); %Debugging output: Numberof active cells
        % Calculation of peak-peak-intervals:
        pkpos = find(randpkloc(:, roi)); % Find peak indices for the current cell
        if numel(pkpos) >= 4
            %disp(['Peak locations for ROI ', num2str(roi), ': ', num2str(pkpos')]); % Debugging output: Peak locations
            period = diff(pkpos);
            %disp(period); %Debugging output: Period
            period_in_seconds = period * seconds_per_frame;
            meanperiod_scrambled(scramble_num,roi) = mean(period_in_seconds);
            deviation_scrambled(scramble_num,roi) = std(period_in_seconds);
            if ~isnan(meanperiod_scrambled(scramble_num, roi)) && meanperiod_scrambled(scramble_num, roi) ~= 0
                CV_scrambled(scramble_num, roi) = (deviation_scrambled(scramble_num, roi) / meanperiod_scrambled(scramble_num, roi)) * 100;
            else
                CV_scrambled(scramble_num, roi) = NaN;
            end
        else
            % If there are fewer than 4 peaks for this ROI, set CV to NaN:
            CV_scrambled(scramble_num, roi) = NaN;
        end
    end
    % Minimum standard deviation and minimum CV for the scramble:
    min_std_dev_scrambled = min(deviation_scrambled(scramble_num, :), [], 'omitnan');
    min_std_dev(scramble_num) = min_std_dev_scrambled;  % Store the minimum standard deviation
    %fprintf('Scramble %d - Minimum standard deviation: %f seconds\n', scramble_num, min_std_dev_scrambled);
end

% Save the minimum standard deviations to a text file:
writematrix(min_std_dev, output + '_minimum_standard_deviations.txt'); 
% Save the CV values for all ROIs and scrambles to a text file (each column = ROI, each row = scramble):
CV_scrambled_cleaned = CV_scrambled(:, ~all(isnan(CV_scrambled), 1));
writematrix(CV_scrambled_cleaned, output + '_CV.txt');
CV_scrambled_list = reshape(CV_scrambled_cleaned, [], 1);
writematrix(CV_scrambled_list, output + '_CV_list.txt');  % Save as a list in a text file

clearvars randframe min_std_dev CV_scrambled meanperiod_scrambled std_dev_scrambled deviation_scrambled CV_scrambled_cleaned num_scrambles period period_in_seconds pkpos scramble_num min_std_dev_scrambled

end

