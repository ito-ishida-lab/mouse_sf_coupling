function dataout = bpFilter(data,fbp,fs)
% bandpass filt the signal
% using designfilt function to design a 8-order IIR bandpass filter df
% using zero-pahse filter to filter the data
% assume input is 2d with 1st dim as time dim or 3d with 3rd dim as time

% INPUT
% data, input data
% fbp, pass band frequency [bplow, bphigh]
% fs, sampling frequency
% -if data is empty, show frequency response of butterworth filter

% written by Ruix. Li in Jun,2020
% - modified in July, 2021


df = designfilt('bandpassiir','FilterOrder',4, ...
         'PassbandFrequency1',fbp(1),'PassbandFrequency2',fbp(2), ...
         'SampleRate',fs);
 
if isempty(data)
    freqz(df,1024,fs)
    return
end
   
if ~strcmpi(class(data),'double')
    warning('casting data into double')
    data = double(data);
end
     
if length(size(data)) == 3
    reshFlg = 1;
    disp('reshape the input data')
    stack = data;
    [d1,d2,T] = size(stack);
    data = permute(reshape(stack,[d1*d2,T]),[2,1]);
else 
    reshFlg = 0;
end

data = double(data);
dataout = filtfilt(df,data);

if reshFlg
    stackout = dataout;
    dataout = reshape(stackout',[d1,d2,T]);
end

end
