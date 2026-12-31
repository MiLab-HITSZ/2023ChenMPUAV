% Corrected UAV benchmark. Launch from a clean session in this repository.
% Default seeds are 91:120. For a one-seed preview, run run_corrected([],1,91).
report = run_corrected();

% Keep the case-by-algorithm summaries available in the MATLAB workspace.
problemMean = report.means(:,:,3);
problemStd  = report.std(:,:,3);
problemVar  = report.var(:,:,3);
