function [pklocs_long, main_analysis, amplitudes] = getpklocs(ifile, minamplitude, minheight, minwidth, maxwidth, seconds_per_frame, output, show_traces, firsttrace, lasttrace, allinoneplot, im, cfile, scaling, gaussian_filter, sinc_filter, sinc_filter_window, do_baseline, gaussian_sigma)
frames = size(ifile,1); 
rois = size(ifile,2);
pklocs_long = zeros(size(ifile,1),size(ifile,2)); %matrix to store peak locations across all ROIs and frames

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
    
end

pklocs = amplitudes > 0; %logical matrix pklocs where entries are true if amplitude is greater than 0
s=size(pklocs,1);
if s<frames
    pklocs_long(1:s,:) = pklocs; %storing the logical matrix in pklocs_long
end

writematrix (pklocs, output + "_pklocs.txt");

%Anzahl der peaks:
peaksum = sum(sum(amplitudes > 0));
peaks_per_10min = peaksum / frames * framespermin*10;
peaks_norm = peaks_per_10min / rois * 100;

%durchschnittliche Amplitude aller Peaks aus allen Rois:
peakamplitudes = reshape(amplitudes(pklocs),1,[]).';
ampmean = mean(peakamplitudes);
writematrix (peakamplitudes, output + "_peakamplitudes.txt");


%durchschnittliche Peak Breite (=Dauer):
peakwidths = reshape(widths(pklocs),1,[]);
meanwidth = mean(peakwidths, 'all');
peakwidths = peakwidths.' * seconds_per_frame;
writematrix (peakwidths, output + "_peakwidths.txt");

%sprintf('Frames = %.0f \n Rois = %.0f',frames, rois)
%sprintf('Main analysis: \n peaks / 10min & 100 cells = %.1f \n Mean amplitude: %.1f \n Mean width of amplitudes = %.1f seconds', peaks_norm, ampmean, meanwidth)

main_analysis(1,1) = "Frames";
main_analysis(1,2) = frames;
main_analysis(2,1) = "Rois";
main_analysis(2,2) = rois;
main_analysis(3,1) = "peaks / 10min & 100 cells";
main_analysis(3,2) = peaks_norm;
main_analysis(4,1) = "Mean peak amplitude";
main_analysis(4,2) = ampmean;
main_analysis(5,1) = "Mean peak width (seconds)";
main_analysis(5,2) = meanwidth;


if show_traces > 0
    if allinoneplot == 1 %display all traces in one plot
        figure()
        hold on
        for trace = firsttrace : lasttrace
            trace_values = ifile(:, trace) - min(ifile(:, trace)); % subtract baseline (minimum intensity value) from each trace
            plot(trace_values + (trace - firsttrace) * 500) %offset to each trace
            plot(PeakInfo(trace).Pklocs, ifile(PeakInfo(trace).Pklocs, trace) - min(ifile(:, trace)) + (trace - firsttrace) * 500, 'o') % plots circles ('o') at the locations (Pklocs) and heights (Pkheight) of the detected peaks
        end
        ylim([-100 (10000 + (firsttrace - 1) * 500)]) %make sure to adjust!!!
        xlabel('Time [sec]')
        hold off
        xt = get(gca, 'XTick'); 
        set(gca, 'XTick', xt, 'XTickLabel', round(xt*seconds_per_frame)) % sets the x-axis tick positions and labels, converting them from frames to seconds
        drawnow
    else %Display each trace in a separate plot
        for trace = firsttrace : lasttrace
            figure()
            plot(ifile(:,trace)) %plot of intensity values of the trace over time
            padding = 0.1; % Adjust the padding as needed
            %ylim([min(ifile(:,trace)) - padding, max(ifile(:,trace)) + padding]); %default: [-100 100]
            hold on
            plot(PeakInfo(trace).Pklocs,PeakInfo(trace).Pkheight, 'o') % plots circles ('o') at the locations (Pklocs) and heights (Pkheight) of the detected peaks
            hold off
            xt = get(gca, 'XTick'); 
            set(gca, 'XTick', xt, 'XTickLabel', round(xt*seconds_per_frame)) % sets the x-axis tick positions and labels, converting them from frames to seconds
            drawnow
        end
    end

    
%initialization of variables for x and y positions of cells
cellnumber = size(cfile,2)/2;
x=zeros(cellnumber,1);
y=zeros(cellnumber,1);
idx = []; % Wichtig: idx initialisieren
for i=firsttrace : lasttrace
    % --- KORREKTUR: Nimm die Koordinate direkt, ohne durch "scaling" zu teilen ---
    x(i) = cfile(1,(i*2)-1);
    y(i) = cfile(1,(i*2));
    idx(i) = i;
    %x(i)= cfile(1,(i*2)-1)/scaling;
    %y(i)= cfile(1,(i*2))/scaling;
    %idx(i)= i;
end
    
figure
imshow(im); %öffnet das Bild
hold on %sorgt dafür dass es bearbeitet wird und kein neuer Plot erstellt wird
b=plot(x,y,'b.');
set(b,'MarkerSize',15);
tx = 10; ty = -10;  % displacement so the text does not overlay the data points
for i=firsttrace : lasttrace % Stelle sicher, dass die Schleife hier auch den richtigen Bereich nutzt
    if idx(i) ~= 0 % Nur plotten, wenn ein Index existiert
        t = text(x(i) + tx, y(i) + ty, num2str(round(idx(i))), 'Color', [1, 0, 0], 'FontSize', 15);
    end
%for i= 1:size(idx,2)
    %t = text(x(i) + tx, y(i) + ty, num2str(round(idx(i))), 'Color', [1, 0, 0], 'FontSize', 15);
    %t = text(x(i)+tx, y(i)+ty, num2str(round(idx(i))));
    %set(t, 'Color',[1, 0 ,0], 'FontSize', 15);
end
drawnow
hold off    
end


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
end

