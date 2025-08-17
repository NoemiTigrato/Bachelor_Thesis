%clearvars;
%Ordner in dem die Unterfunktionen sind
%Ordner in dem sich die _mean intensity.txt, die _center.txt und die max
%projection.png Dateien befinden.
%cd '/Users/davidhausmann/Desktop/test';
cd('/Users/noemitigrato/Documents/MATLAB/Macroanalysed/Exp29DMSO/');


%einlesen der mean intensities
mean_intensities = dir ('*mean intensities.txt'); %hier kann man das entsprechende Pattern einfügen (* steht für alles)
numberoffiles = length(mean_intensities);
if isempty(mean_intensities)
    disp('No mean intensity files found.');
    return;
end
for repetition=1 : numberoffiles

    clearvars -except currentfolder mean_intensities numberoffiles repetition close_all_windows
    
    path_mean_intensities = mean_intensities(repetition).name;
    ifile_raw = readmatrix(path_mean_intensities);
    ifile_raw = ifile_raw(2:end,2:end);  % bei mean intensities muss noch die erste Spalte gelöscht werden! 
    ifile = ifile_raw;
    path = path_mean_intensities(1:length(path_mean_intensities)-21); %löscht "_mean intensities.txt" (löscht die letzten 21 zeichen)
    fprintf(path);
    fprintf('\n');
    %einlesen des center.txt file
    center = path + "_center.txt";
    cfile = readmatrix(center);
    cfile = cfile(2,2:end);
    
    %einlesen der max intensity projection der Zellen
    image = path + "_max projection.png";
    im = imread(image);
    resize_image = 1000/size(im,1);
    
    pklim = 4; %Mindestanzahl der peaks die eine Zelle haben muss um berücksichtigt zu werden.              default: 4
    minwidth = 1; %minimum width of peaks for the "getpklocs" function (adjust if using sincfilter)
    maxwidth = 115; %die Mindestbreite der Peaks für die Funktion "getpklocs" in Sekunden                   default: 115
    minheight = 0; %minimum height of peaks for the "getpklocs" function (adjust if using sincfilter)
    minamplitude = 4; %die Mindestamplitude der Peaks für die Funktion "getpklocs" musste ich von 10 auf 5 ändern um %Prominence            default: 10
    seconds_per_frame = 1.86;           %1.56 in vitro (*2 für S24 in vitro data); 1.92 in vivo 
    scaling = 1.2479
    %scaling = 0.446;          %Monolayer: 0.52  in vivo: 0.593  %x- & y-Skalierung der Aufnahme
    
    factor = 7; %bestimmt die Größe der Kreise
    percent_most_active = 1; % Default: 100; set this to any percentage of most active cells to display in the plot
    
    %periodicity
    do_min_std = 1; %original approach
    do_CV = 0; %new approach
    thresh_std = 60; %Maximale Standartabweichung der Abstände  zwischen den Peaks in Sekunden               default: 15
    CV_threshold = 15; %coefficient of variation

    %baseline correction:
    do_baseline = 1;
    % 0: no baseline correction
    % 1: subtraction of mean of each frame from each cell (David's method)
    % 2: subtraction of median of each frame from each cell
    % 3: subtraction of mean of each cell from that specific cell

    %filter:
    gaussian_filter = 1;
        gaussian_sigma = 5; %default: 10
    sinc_filter = 0;
        sinc_filter_window = 475; %blackman window length

    close_all_windows = 1;
    %----------------------------------------------------------------------------------------------
    %----------------------------------------------------------------------------------------------
    
    im = imresize(im,resize_image);
    scaling = scaling/resize_image;
    
    %getpklocs
    frames = size(ifile,1);
    rois = size(ifile,2);
    pklocs_long = zeros(size(ifile_raw,1),size(ifile_raw,2));
    
    framespermin = 60/seconds_per_frame;
    
    %baseline correction:
    if do_baseline == 0
        ifile = ifile;
    elseif do_baseline == 1
        %Zieht von jedem Rois durch den Durchschnitt aller Rois ab
        framemean=zeros(1,size(ifile,2)); %vector to store the mean intensity of each frame
        for frame=1 : size(ifile,1) %iterates through each frame 
            framemean(1,frame) = mean(ifile(frame,:)); %Durchschnitt der Zeile = Durchschnitt des Frames
            for roi=1 : size(ifile,2) %iterates through each cell in the current frame
                ifile(frame,roi) = ifile(frame,roi) - framemean(1,frame); %Intensität der Zelle - Durchschnitt des Frames
            end
        end
    elseif do_baseline == 2
        %Subtraction of median of all rois from each roi:
        framemedian=zeros(1,size(ifile,2)); %vector to store the median intensity of each frame
        for frame = 1:size(ifile, 1) %iterates through each frame
            framemedian = median(ifile(frame, :)); % Calculate the median of each frame across all traces
            for roi = 1:size(ifile, 2) %iterates through each cell in the current frame
                ifile(frame, roi) = ifile(frame, roi) - framemedian; % Subtract the median of each frame from each trace
            end
        end
    elseif do_baseline == 3
        %Subtraction of mean of trace from that specific trace:
        for trace = 1:rois
            framemean = mean(ifile(:, trace)); % Calculate the mean of each trace individually across all frames
            ifile(:, trace) = ifile(:, trace) - framemean; % Subtract the mean of each trace from that specific trace
        end
    end

    %Filter:
    if gaussian_filter > 0
        ifile = gaussfilt(ifile, seconds_per_frame, gaussian_sigma); %Applying Gaussian filter to each ROI
    end
    if sinc_filter > 0
        ifile = sincfilt(ifile, sinc_filter_window) %Applying sinc filter to each ROI
    end

    %ifile_vector = ifile(:);
    %deviation = std(ifile_vector);
    
    for trace = 1:size(ifile,2)
        
        %jetzt wird 'findpeaks' ausgeführt
        %wir bekommen die Höhe, die Position, die Breite und die Amplitude der
        %Peaks (height,locs, width, amp):

        warnState = warning('off', 'all');
        [height,locs, width, amp]   = findpeaks(ifile(:,trace), 'MinPeakProminence',(minamplitude), 'MinPeakHeight', (minheight), 'MinPeakWidth', (minwidth/seconds_per_frame), 'MaxPeakWidth', (maxwidth/seconds_per_frame));
        warning(warnState);
        PeakInfo(trace).Pklocs      = locs;
        PeakInfo(trace).Pkheight    = ifile(locs,trace);

        amplitudes(locs,trace)      = amp;
        widths(locs,trace)          = width;

        %debugging:
        %disp(['Trace ', num2str(trace)]);
        %disp('Locs:');
        %disp(locs);
        %disp('Height:');
        %disp(height);
        
    end
    
    pklocs = amplitudes > 0; %logical matrix pklocs where entries are 1 if amplitude is greater than 0
    s=size(pklocs,1);
    pklocs_long = zeros(s, size(pklocs, 2)); % resizing pklocs_long to match the current pklocs size
    pklocs_long(1:s,:) = pklocs; %storing the logical matrix in pklocs_long

    
    numberofpeaks = sum(pklocs,1);
    fprintf('Activity: %.0f\n',sum(numberofpeaks)); % activity = total number of peaks

    
    %----------------------------------------------------------------------------------------------
    %----------------------------------------------------------------------------------------------
    
    %find_periodicity:
    meanperiod = NaN(1,size(pklocs,2));
    deviation = NaN(1,size(pklocs,2));
    CV = NaN(1,size(pklocs,2));
    cellsabove3peaks = 0;
    
    for roi = 1 : size(pklocs,2) %loop over cells
    
        if sum(pklocs(:,roi)) >= 4 %if sum of peaks in current ROI is greater than or equal to pklim (default pklim = 4)
        
            cellsabove3peaks = cellsabove3peaks + 1;
            cellsabove3peaks_loc(cellsabove3peaks) = roi;
            pkpos = find(pklocs(:,roi)); %find frame indices of peaks in current ROI
            %disp(pkpos);

            if sum(pklocs(:,roi)) >= 4 %if sum of peaks in current ROI is greater than or equal to 4 (default pklim = 4)
                %calculation of periods between consecutive peaks:
                period = zeros(1,size(pkpos,1)-1); %row vector with the number of elements equal to one less than the number of peaks (period between consecutive peaks is one less than the total number of peaks!)
                for i = 1 : size(pkpos,1)-1 %prevents an out-of-bounds error when accessing pkpos(i+1) inside the loop because the loop only goes up to the second-to-last element, ensuring that pkpos(i+1) is always within the bounds of the vector
                    period(i) = pkpos(i+1) - pkpos(i); %period = duration between current peak and next peak
                end
                
                meanperiod(roi) = mean(period);
                deviation(roi) = std(period);

                %debugging:
                %disp(['ROI ', num2str(roi)]);
                %disp('Period:');
                %disp(period);
                %disp('Mean Period:');
                %disp(meanperiod(roi));
                %disp('Deviation:');
                %disp(deviation(roi));

                % Calculation of coefficient of variation (CV)
                meanperiod_in_seconds = meanperiod(roi) * seconds_per_frame;
                deviation_in_seconds = deviation(roi) * seconds_per_frame;
                if ~isnan(meanperiod_in_seconds) && meanperiod_in_seconds ~= 0 % to avoid division by NaN or zero
                    CV(roi) = (deviation_in_seconds / meanperiod_in_seconds) * 100;  % CV in percentage
                else
                    CV(roi) = NaN;
                end
            end
        end            
        clear pkpos period meanperiod_in_seconds deviation_in_seconds          
    end

    %Cell analysis loop:
    cellnumber = size(cfile,2)/2;
    periodicity = zeros(1,cellnumber); %array to store 1 for periodic cell and 0 for non-periodic cell
    x1=zeros(cellnumber,1);
    y1=zeros(cellnumber,1);
    for i=1 : cellnumber %loop over cells
        if do_min_std > 0
            %disp(['Thresh value: ', num2str(thresh)]);
            if deviation(i) <= thresh_std/seconds_per_frame %if periodic cell:
                periodicity(i) = 1;
            end
        elseif do_CV > 0
            if CV(i) <= CV_threshold %if periodic cell;
                periodicity(i) = 1;
            end
        end
        x1(i)= cfile(1,(i*2)-1)/scaling;
        y1(i)= cfile(1,(i*2))/scaling;
        %disp('Cell Coordinates:');
        %disp([x1, y1]);
    end

    %disp('Periodicity Classification:');
    %disp(periodicity);

    %{
    % Plot periodicity for verification
    figure;
    bar(periodicity);
    title('Periodicity Classification');
    xlabel('ROI Index');
    ylabel('Is Periodic (1) or Not (0)');
    %}

    fprintf('Periodic cells: %.0f\n\n',sum(periodicity)); %print total number of periodic cells
    
    figure('Name','Periodic Cells');
    imshow(im); %öffnet das Bild
    hold on %sorgt dafür dass es bearbeitet wird und kein neuer Plot erstellt wird
    for i=1 : cellnumber
        if numberofpeaks(i) == 0 %if number of peaks is zero
            numberofpeaks(i) = 0.25; %number of peaks set to 0.25 -> cells with no peaks still visible in plot 
        end
        if periodicity(i) == 1  
           b=plot(x1(i),y1(i),'b.','MarkerSize',numberofpeaks(i)*factor*1000/size(pklocs,1)); %blue point for periodic cell
        else
            b=plot(x1(i),y1(i),'g.','MarkerSize',numberofpeaks(i)*factor*1000/size(pklocs,1)); %green point for non-periodic cell
        end
    end 
       
    hold off

    % === direkt nach Deinem Periodic-Cells-Plot und hold off ===
    drawnow;
    
    % 1) Marker-Sizes berechnen
    frames = size(pklocs,1);
    base   = factor * 1000 / frames;
    ms_non = 5   * base;    % Grösse für „Non-periodic"
    ms_per = 5   * base;    % Grösse für „Periodic"
    ms2    = 2   * base;    % 2 peaks
    ms5    = 5   * base;    % 5 peaks
    ms15   = 15  * base;    % 15 peaks
    
    % 2) Neue, unsichtbare Achse direkt unter dem Bild anlegen
    ax = gca;
    pos = ax.Position;        % [left bottom width height]
    legendHeight = 0.10;      % Legenden-Höhe (10% der Figure)
    legAx = axes( ...
        'Units','normalized', ...
        'Position',[pos(1), pos(2)-legendHeight, pos(3), legendHeight], ...
        'Visible','off' ...
    );
    hold(legAx,'on');
    
    % 3) Legendeneinträge gleichmäßig verteilen
    x = linspace(0.05, 0.95, 5);  % 5 Positionen für 5 Einträge
    y = 0.5;
    
    scatter(legAx, x(1), y, ms_non, 'g', 'filled');
    text   (legAx, x(1)+0.02, y, 'Non-periodic cell', 'VerticalAlignment','middle');
    
    scatter(legAx, x(2), y, ms_per, 'r', 'filled');
    text   (legAx, x(2)+0.02, y, 'Periodic cell',     'VerticalAlignment','middle');
    
    scatter(legAx, x(3), y, ms2,  'k', 'filled');
    text   (legAx, x(3)+0.02, y, '2 peaks',            'VerticalAlignment','middle');
    
    scatter(legAx, x(4), y, ms5,  'k', 'filled');
    text   (legAx, x(4)+0.02, y, '5 peaks',            'VerticalAlignment','middle');
    
    scatter(legAx, x(5), y, ms15, 'k', 'filled');
    text   (legAx, x(5)+0.02, y, '15 peaks',           'VerticalAlignment','middle');
    
    hold(legAx,'off');

    drawnow
    savefig(path + "_periodicity.fig")
    exportgraphics(gcf,path + "_periodicity.pdf",'ContentType','vector')

    hold on
    for i=1 : cellnumber
        tx = 0; ty = 0;  % displacement so the text does not overlay the data points
        t = text(x1(i)+tx, y1(i)+ty, num2str(i));
        set(t, 'Color','r', 'FontSize', 7.5)
        set(t, 'horizontalAlignment', 'center')
    end
    
    hold off
    drawnow 
    savefig(path + "_periodicity_numbers.fig")
    exportgraphics(gcf,path + "_periodicitynumbers.pdf",'ContentType','vector')
    
    %----------------------------------------------------------------------------------------------
    %----------------------------------------------------------------------------------------------
    %Top Traces Plot:
    [~, sorted_indices] = sort(sum(pklocs,1), 'descend'); % Sort cells by number of peaks
    num_to_display = ceil((percent_most_active / 100) * cellnumber); % Number of cells to display
    top_active_cells = sorted_indices(1:num_to_display); % Indices of top N% active cells

    figure('Name', [num2str(percent_most_active) ' % Top Active Traces']);
    hold on
    
    if percent_most_active == 100
        shiftX = 1; %change shift in x-dim
        shiftY = 10; %change shift in y-dim
        scaleY = max(max(ifile_raw))/1000; %change scaling in y-dim
        for idx = 1:length(top_active_cells)
            trace = top_active_cells(idx);
            hold on
            shiftXi = (size(ifile_raw,2)-trace)*shiftX; %horizontal shift
            shiftYi = -(trace-1)*shiftY; %vertical shift
            baseline = min(ifile_raw(1,trace)); %baseline value
            ifile_plot = NaN(1,size(ifile_raw,1)+shiftXi);
            ifile_plot(shiftXi+1:end) = ifile_raw(:,trace);
            if periodicity(trace) == 1
                plot((ifile_plot-baseline)/scaleY+shiftYi,'r','LineWidth',1.5) %periodic trace in red with thick line
                %t = text(shiftXi-10,shiftYi,num2str(trace), 'Color', 'r');%text labels for periodic cells
            else
                %plot((ifile_plot-baseline)/scaleY+shiftYi,'k')
                plot((ifile_plot-baseline)/scaleY+shiftYi,'LineWidth',0.5) %non-periodic trace with thin line
                %t = text(shiftXi-10,shiftYi,num2str(trace), 'Color', 'k'); %text labels for non-perioidc cells
            end
            %set(t, 'horizontalAlignment', 'right') %horizontal alignment of text labels
            %ylim([-(cellnumber)*shiftY 1000]); %y-axis limits
            hold on
            %plot(PeakInfo(trace).Pklocs,PeakInfo(trace).Pkheight, 'o') %plotting peaks
            hold on
        end
    else
        % Plot top % traces with vertical offset, different colors and peak markers
        max_range = 0;
        for idx = 1:length(top_active_cells)
            trace = top_active_cells(idx);
            trace_range = max(ifile(:, trace)) - min(ifile(:, trace));
            max_range = max(max_range, trace_range); % find max range to use as safe offset
        end
        offset_step = max_range * 1.2;  % add a 20% buffer between traces
        for idx = 1:length(top_active_cells)
            trace = top_active_cells(idx);
            trace_values = ifile(:, trace) - min(ifile(:, trace));
            offset = (idx - 1) * offset_step;
            plot(trace_values + offset) % automatically uses different color for each
            if periodicity(trace) == 1
                plot(trace_values + offset, 'LineWidth', 2.5); % bold for periodic
            else
                plot(trace_values + offset, 'LineWidth', 0.5); % thin for non-periodic
            end
            plot(PeakInfo(trace).Pklocs, ifile(PeakInfo(trace).Pklocs, trace) - min(ifile(:, trace)) + offset, 'o');
            text(size(ifile, 1) + 5, offset, ['ROI ' num2str(trace)], 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        end
    end
    set(gca,'visible','off')
    set(gca,'xtick',[])
    xlabel('Time [sec]')
    xt = get(gca, 'XTick'); 
    set(gca, 'XTick', xt, 'XTickLabel', round(xt * seconds_per_frame)) % convert to seconds
    set(gca,'xticklabel',[])
    set(gca,'ytick',[])
    set(gca,'yticklabel',[])  
    hold off
    drawnow
    if percent_most_active == 100
        savefig(path + "_alltraces.fig");
        exportgraphics(gcf,path + "_alltraces.pdf",'ContentType','vector');
        exportgraphics(gcf,path + "_alltraces.png");
    else
        savefig(path + "_top" + num2str(percent_most_active) + "percent_traces.fig");
        exportgraphics(gcf, path + "_top" + num2str(percent_most_active) + "percent_traces.pdf", 'ContentType', 'vector');
        exportgraphics(gcf, path + "_top" + num2str(percent_most_active) + "percent_traces.png");
    end

if close_all_windows > 0
    close all
end

% —– NEU: Peaks‐Tabelle pro 10 Min pro Zelle bauen —–
% Gesamt­dauer in Minuten berechnen
total_minutes   = frames * seconds_per_frame / 60;
% Peaks pro 10 Min pro Zelle
peaks_per_10min = numberofpeaks / total_minutes * 10;

% Tabelle initialisieren beim ersten Durchlauf
if repetition == 1
    Results = table('Size',[0 3], ...
                    'VariableTypes',{'string','double','double'}, ...
                    'VariableNames',{'Dataset','CellIndex','PeaksPer10min'});
end

% Für jede Zelle einen Eintrag anfügen
for roi = 1:numel(numberofpeaks)
    Results = [Results; { string(path), roi, peaks_per_10min(roi) }];
end

% (Optional) Zwischenspeichern als CSV
writetable(Results,'peaks_per_10min_per_cell.csv');

% —– Ende der neuen Tabelle —–

fprintf('\n\n\n');
end

%Helper function for Gaussian filtering:
function ifile=gaussfilt(ifile, seconds_per_frame, gaussian_sigma)
for g=1 : size(ifile,2) % g as an index to iterate over the columns of the ifile
    ifile(:,g) = imgaussfilt(ifile(:,g), gaussian_sigma/seconds_per_frame); %% default: "10" %Applies Gaussian filtering to the intensity values of the g-th trace
end
end

%Helper function for detrending:    %detrends the intensity values over time using a sync filter
function ifile = sincfilt(ifile, sinc_filter_window)
    % Validate input: sinc_filter_window must be positive
    assert(sinc_filter_window > 0, 'sinc_filter_window must be positive!');
    f_c = 0.2; % default cutoff frequency (0. to 0.5)
    res = zeros(1, sinc_filter_window + 1);
    for x = 0:sinc_filter_window
        % this is the non-vectorizable part
        if x == sinc_filter_window / 2
            res(x + 1) = 2 * pi * f_c;
            continue;
        end
        r = sin(2 * pi * f_c * (x - sinc_filter_window / 2)) / (x - sinc_filter_window / 2);  % the sinc filter unwindowed
        r = r * (0.42 - 0.5 * cos(2 * pi * x / sinc_filter_window) + 0.08 * cos(4 * pi * x / sinc_filter_window));  % blackman window
        res(x + 1) = r;
    end
    res = res / sum(res);
    for g = 1:size(ifile, 2)
        % Apply sinc filter to the intensity values of the g-th trace
        ifile(:, g) = conv(ifile(:, g), res, 'same');
    end
    for i = 1:length(numberofpeaks)
    fprintf('Cell %d has %d peaks.\n', i, numberofpeaks(i));
end
end

