% ABBA - Agent-Based Boiling Analytics
% Version 2.0
% Copyright (c) 2024-2026 The ABBA authors.
% Authors: Jiajun Wang, Masahiro Iwai, Akiko Kaneko, Biao Shen
%
% Released under the MIT License; see LICENSE at the repository root.

function [ver, release_date] = abba_version()
% ABBA_VERSION  Model version string and its release date.
%   [ver, release_date] = abba_version() returns '2.0' and '2026-07-29'.
%   ABBA.m prints both and writes them to version_<timestamp>.json in
%   each attempt folder.
ver = '2.0';
release_date = '2026-07-29';
end
