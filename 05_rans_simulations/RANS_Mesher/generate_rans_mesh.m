function [HybridMesh, Diagnostics] = generate_rans_mesh(inputFile, configFile, outputFile)
%GENERATE_RANS_MESH Standalone 2-D SU2 Euler-to-hybrid mesh generator.
%   [M,D] = generate_rans_mesh('mesh.su2','boundary_layer.cfg','mesh_rans.su2')
%   Requires base MATLAB (R2019b or later recommended). No external mesher.
%   Input: one linear triangular SU2 zone with a closed airfoil marker.
%   All lengths use the input mesh coordinate units. The Euler mesh is never
%   modified outside the strict cavity. The output is written only on success.
%   Shock detection is geometric and heuristic, not a flow-field detector.
%   Transition heights/gradation are objectives, not hard guarantees.

if nargin ~= 3, error('Usage: generate_rans_mesh(inputFile,configFile,outputFile)'); end
startTime = tic;
C = readConfig(configFile);
assert(~strcmp(char(inputFile),char(outputFile)), 'Use a distinct output file.');
[okIn,inAttr]=fileattrib(inputFile);
if okIn && isfile(outputFile)
    [okOut,outAttr]=fileattrib(outputFile);
    assert(~okOut || ~strcmp(inAttr.Name,outAttr.Name),'Input and output resolve to the same file.');
end
if isfile(outputFile)
    warning('HybridMesh:ExistingOutput','Existing output is replaced only after successful validation.');
end
say(C,'[01/08] Reading SU2 mesh');
R = readSU2(inputFile);
scale = max(max(R.P)-min(R.P));
assert(scale > 0,'Invalid mesh extent.');
% Geometric tolerances are coordinate-scale roundoff, not smoothing tolerances.
tol = 64*eps(max([1;abs(R.P(:));scale]));
clockwiseCount=nnz(triAreas(R.P,R.T)<0);
R.T = orientTriangles(R.P,R.T);
if clockwiseCount>0, say(C,'  Normalized orientation of %d clockwise input triangles (same vertices and edges).',clockwiseCount); end
checkTopology(R.P,R.T,zeros(0,4),R.Markers,tol);
wallMarker = find(strcmp({R.Markers.name},'airfoil'));
assert(isscalar(wallMarker),'Exactly one airfoil marker is required.');
wallIDs = orderedLoop(R.Markers(wallMarker).edges);
originalWall = R.P(wallIDs,:);
if signedArea(originalWall)<0, wallIDs=flipud(wallIDs); originalWall=flipud(originalWall); end
checkSimple(originalWall,tol,'Original airfoil');
[V,wallCorners] = simplifyWall(originalWall,tol);
G = curve(V);
assert(all(nearestCurve(originalWall,G)<=8*tol),'Collinear simplification changed the original wall.');
G.tol = tol;
G.source = sourceWall(G,originalWall,wallCorners);
G.chordFrame = chordFrame(G);
G.chord = G.chordFrame.length;
CavityCurve = cavityCurve(G,C);
checkSimple(CavityCurve,tol,'Requested cavity');
assert(all(allInside(V,CavityCurve,tol)),'Cavity does not contain the airfoil.');

say(C,'[02/08] Reconstructing polygonal wall (%d geometric vertices)',size(V,1));
if C.PLOT_MESH
    % One independent, large figure per diagnostic stage.
    figureNames = {'Original Euler mesh', 'Detected shock candidates', ...
        'Extracted cavity', 'Quadrilateral boundary layer', ...
        'Transition and stitching', 'Final hybrid mesh'};
    ax = gobjects(6,1);
    for i = 1:6
        offset = 0.018*(i-1);
        fig = figure('Name',sprintf('%02d - %s',i,figureNames{i}), ...
            'NumberTitle','off','WindowStyle','normal','Units','normalized', ...
            'Position',[0.05+offset,0.12-offset,0.82,0.76]);
        ax(i) = axes('Parent',fig);
        title(ax(i),figureNames{i},'Interpreter','none');
    end
    viewMesh(ax(1),R.P,R.T,zeros(0,4),originalWall,'Original Euler mesh',G);
else
    ax=[];
end
say(C,'[03/08] Building Euler geometric metric and detecting shock candidates');
F = referenceField(R,G,C,CavityCurve);
if ~isempty(ax)
    viewMesh(ax(2),R.P,R.T,zeros(0,4),originalWall,'Detected shock candidates',G);
    hold(ax(2),'on');
    if any(F.shock), patch(ax(2),'Faces',R.T(F.shock,:),'Vertices',R.P,'FaceColor',[.85 .25 .10],'EdgeColor','none','FaceAlpha',.7); end
    drawnow limitrate;
end
say(C,'[04/08] Rediscretizing airfoil');
[W,seg,frac,breaks] = discretizeWall(G,F,C);
say(C,'[05/08] Extracting strict cavity; preserving all cut triangles');
[removed,outerIDs] = extractCavity(R,wallIDs,CavityCurve,tol);
outer = R.P(outerIDs,:);
if ~isempty(ax)
    viewMesh(ax(3),R.P,R.T(~removed,:),zeros(0,4),originalWall,'Extracted cavity',G);
    hold(ax(3),'on'); plotLoop(ax(3),CavityCurve,'--r'); plotLoop(ax(3),outer,'-b'); drawnow limitrate;
end
say(C,'[06/08] Constructing quadrilateral boundary layer');
B = boundaryLayer(G,W,seg,frac,breaks,C,CavityCurve,outer);
if ~isempty(ax), viewMesh(ax(4),B.P,zeros(0,3),B.Q,originalWall,'Quadrilateral boundary layer',G); end

% All newly generated nodes are appended. Original interface IDs are reused.
P = [R.P;B.P];
shift = size(R.P,1);
Q = B.Q+shift;
wallNew = B.wallIDs+shift;
frontIDs = B.frontIDs+shift;

say(C,'[07/08] Advancing anisotropic triangular fronts and stitching');
[P,TT,frontIDs,transInfo] = advanceTransition(P,frontIDs,outer,F,C,G);
[P,TS,stitchInfo] = stitch(P,frontIDs,outerIDs,R,removed,F,C,G);
T = [R.T(~removed,:);TT;TS];
markers=R.Markers;
markers(wallMarker).edges=[wallNew,wallNew([2:end 1])];
if ~isempty(ax), viewMesh(ax(5),P,[TT;TS],Q,originalWall,'Transition and stitching',G); end

say(C,'[08/08] Validating and exporting');
% Preserve original Euler connectivity and coordinates before compaction.
assert(isequal(T(1:nnz(~removed),:),R.T(~removed,:)),'Exterior connectivity changed.');
assert(isequal(P(1:shift,:),R.P),'Original node coordinates changed.');
checkWallGeometry(G,P(wallNew,:),tol);
checkTopology(P,T,Q,markers,tol);
% A positive oriented cell complex with identical, simple physical boundary
% has winding number one in the fluid and zero outside: no overlap or hole.
% The oriented-edge checks below also reject nonconforming internal edges.
area0=sum(triAreas(R.P,R.T));
area1=sum(triAreas(P,T))+sum(quadAreas(P,Q));
areaError=abs(area1-area0);
areaTol=max(1e-10*area0, 256*eps(max(1,area0))*sqrt(size(T,1)+size(Q,1)));
assert(areaError<=areaTol,'Domain area changed: %.16g (tolerance %.16g).',areaError,areaTol);
[HybridMesh,oldToNew] = compactMesh(P,T,Q,markers);
assert(isequal(HybridMesh.Points(oldToNew(unique(R.T(~removed,:))),:),R.P(unique(R.T(~removed,:)),:)), 'Exterior nodes changed after compaction.');
writeSU2(outputFile,HybridMesh);
Diagnostics=struct('OriginalNodes',size(R.P,1),'OriginalTriangles',size(R.T,1), ...
    'PreservedTriangles',nnz(~removed),'RemovedTriangles',nnz(removed), ...
    'PreservedFraction',nnz(~removed)/size(R.T,1), ...
    'OriginalWallNodes',size(originalWall,1),'WallNodes',numel(wallNew), ...
    'BoundaryLayerQuads',size(Q,1),'BoundaryLayerThickness',C.BL_THICKNESS, ...
    'LastLayerHeight',C.heights(end),'ShockTriangles',nnz(F.shock), ...
    'ShockComponents',F.shockComponents,'TransitionTriangles',size(TT,1), ...
    'StitchingTriangles',size(TS,1),'Transition',transInfo,'Stitching',stitchInfo, ...
    'FinalNodes',size(HybridMesh.Points,1),'FinalElements',size(T,1)+size(Q,1), ...
    'NormalizedInputTriangles',clockwiseCount,'DomainAreaError',areaError,'ElapsedSeconds',toc(startTime),'Valid',true);
if ~isempty(ax), viewMesh(ax(6),HybridMesh.Points,HybridMesh.Triangles,HybridMesh.Quadrilaterals,originalWall,'Final hybrid mesh',G); end
say(C,'\n--- MESH SUMMARY ---');
say(C,'Original triangles   : %d',Diagnostics.OriginalTriangles);
say(C,'Preserved triangles  : %d (%.2f%%)',Diagnostics.PreservedTriangles,100*Diagnostics.PreservedFraction);
say(C,'Detected shock cells : %d (%d components)',nnz(F.shock),F.shockComponents);
say(C,'Wall nodes           : %d original, %d added',Diagnostics.OriginalWallNodes, ...
    Diagnostics.WallNodes-Diagnostics.OriginalWallNodes);
say(C,'BL quads             : %d',size(Q,1));
say(C,'BL thickness / h_N   : %.8g / %.8g',C.BL_THICKNESS,C.heights(end));
say(C,'Transition fronts    : %d (%s)',transInfo.Fronts,transInfo.StopReason);
say(C,'Full first-height strip: %d (height ratio %.3g)',transInfo.FirstHeightAchieved,transInfo.MinFirstHeightRatio);
say(C,'Transition / stitch  : %d / %d triangles',size(TT,1),size(TS,1));
say(C,'Final nodes/elements : %d / %d',Diagnostics.FinalNodes,Diagnostics.FinalElements);
say(C,'Domain area error    : %.3e',areaError);
say(C,'Geometry, exterior preservation, cell validity and conformity: PASS');
say(C,'Elapsed time         : %.2f s',Diagnostics.ElapsedSeconds);
say(C,'Output               : %s',char(outputFile));
end

%% Configuration and SU2 I/O
function C=readConfig(file)
raw=splitlines(string(fileread(file)));
C=struct();
keys={'BL_FIRST_HEIGHT','BL_GROWTH_RATIO','BL_THICKNESS','BL_N_LAYERS', ...
    'BL_FAN_ENABLE','BL_FAN_SIZE','BL_FAN_ANGLE','SHOCK_REFINEMENT', ...
    'SHOCK_MIN_ANISOTROPY','SHOCK_MIN_NORMAL_EXTENT','CAVITY_SCALE_X','CAVITY_SCALE_Y', ...
    'TRANSITION_GROWTH_RATIO','PLOT_MESH','VERBOSE'};
flags={'BL_FAN_ENABLE','SHOCK_REFINEMENT','PLOT_MESH','VERBOSE'};
legacyWallSize=false;
for i=1:numel(raw)
    line=strtrim(regexprep(char(raw(i)),'%.*$',''));
    if isempty(line),continue;end
    t=regexp(line,'^([A-Z_]+)\s*=\s*(\S+)\s*$','tokens','once');
    assert(~isempty(t),'Invalid configuration line %d.',i);
    k=t{1}; val=t{2};
    if strcmp(k,'WALL_SIZE')
        assert(~legacyWallSize,'Duplicate parameter: WALL_SIZE.');
        legacyWallSize=true;
        continue;
    end
    assert(ismember(k,keys)&&~isfield(C,k),'Unknown or duplicate parameter: %s.',k);
    if ismember(k,flags)
        assert(ismember(upper(val),{'YES','NO'}),'Expected YES/NO: %s.',k); C.(k)=strcmpi(val,'YES');
    elseif strcmpi(val,'AUTO') && ismember(k,keys(1:4)), C.(k)=NaN;
    else
        C.(k)=str2double(val); assert(isfinite(C.(k)),'Invalid numeric value: %s.',k);
    end
end
if legacyWallSize
    warning('HybridMesh:LegacyWallSize','WALL_SIZE is obsolete and ignored. Wall spacing comes from the Euler airfoil edges.');
end
assert(all(isfield(C,keys)),'Configuration is missing required parameters.');
x=[C.BL_FIRST_HEIGHT C.BL_GROWTH_RATIO C.BL_THICKNESS C.BL_N_LAYERS];
a=find(isnan(x)); assert(numel(a)<=1,'At most one BL geometry parameter can be AUTO.');
assert(all(x(~isnan(x))>0),'BL geometry parameters must be positive.');
if ~isnan(x(2)),assert(x(2)>=1,'BL_GROWTH_RATIO must be >= 1.');end
if ~isnan(x(4)),assert(x(4)==round(x(4))&&x(4)<=10000,'Invalid BL_N_LAYERS.');end
if ~isempty(a)
    switch a
        case 1, x(1)=x(3)/layerSum(x(2),x(4));
        case 2
            assert(x(3)>=x(1)*x(4),'No growth ratio >= 1 satisfies the requested BL.');
            if abs(x(3)-x(1)*x(4))<=1e-12*x(3),x(2)=1;
            else
                assert(x(4)>1,'Growth ratio is undefined for one layer.');
                hi=2; while x(1)*layerSum(hi,x(4))<x(3),hi=hi*2;end
                x(2)=fzero(@(r)x(1)*layerSum(r,x(4))-x(3),[1 hi]);
            end
        case 3, x(3)=x(1)*layerSum(x(2),x(4));
        case 4
            if x(2)==1,n=x(3)/x(1);else,n=log1p(x(3)*(x(2)-1)/x(1))/log(x(2));end
            x(4)=round(n);
            % The explicitly supplied ratio is not changed: reject if incompatible.
            assert(abs(n-x(4))<=1e-8*max(1,n),'AUTO layer count is noninteger; specify N and set thickness or ratio to AUTO.');
    end
end
assert(all(isfinite(x))&&all(x>0)&&x(4)==round(x(4))&&x(4)<=10000,'Invalid resolved BL parameters.');
assert(x(2)>=1,'BL growth ratio must be >= 1.');
C.heights=x(1)*x(2).^(0:x(4)-1); C.distances=[0 cumsum(C.heights)];
assert(abs(C.distances(end)-x(3))<=1e-8*max(x(3),realmin),'Inconsistent BL geometry parameters.');
C.BL_FIRST_HEIGHT=x(1); C.BL_GROWTH_RATIO=x(2); C.BL_THICKNESS=C.distances(end); C.BL_N_LAYERS=x(4);
assert(C.BL_FAN_SIZE>=2&&mod(C.BL_FAN_SIZE,2)==0,'BL_FAN_SIZE must be a positive even integer.');
assert(C.BL_FAN_ANGLE>0&&C.BL_FAN_ANGLE<180,'BL_FAN_ANGLE must be in (0,180) degrees.');
assert(C.SHOCK_MIN_ANISOTROPY>1&&C.SHOCK_MIN_NORMAL_EXTENT>0,'Invalid shock settings.');
assert(C.CAVITY_SCALE_X>1&&C.CAVITY_SCALE_Y>1&&C.TRANSITION_GROWTH_RATIO>1,'Invalid cavity or transition growth.');
end
function y=layerSum(r,n)
if r==1,y=n;else,y=expm1(n*log(r))/(r-1);end
end
function R=readSU2(file)
f=fopen(file,'rt'); assert(f>=0,'Cannot open input mesh.'); clean=onCleanup(@()fclose(f));
R=struct('P',[],'T',[],'Markers',struct('name',{},'edges',{}));
seenDim=false; seenP=false; seenT=false; seenM=false;
while true
    line=nextLine(f); if isempty(line),break;end
    tok=regexp(line,'^([A-Z_]+)\s*=\s*(.*?)\s*$','tokens','once');
    assert(~isempty(tok),'Unexpected SU2 header: %s',line);
    key=tok{1}; value=tok{2};
    switch key
        case 'NDIME',assert(~seenDim&&str2double(value)==2,'Only one 2-D zone is supported.');seenDim=true;
        case 'NELEM'
            assert(~seenT,'Repeated NELEM.');seenT=true;n=parseCount(value);T=zeros(n,3);
            for i=1:n
                z=sscanf(nextLine(f),'%f').'; assert((numel(z)==4||numel(z)==5)&&z(1)==5,'Only linear triangle input elements are supported.'); T(i,:)=z(2:4)+1;
            end
            R.T=T;
        case 'NPOIN'
            assert(~seenP,'Repeated NPOIN.');seenP=true;n=parseCount(value);P=zeros(n,2);used=false(n,1);
            for i=1:n
                z=sscanf(nextLine(f),'%f').'; assert(numel(z)==2||numel(z)==3,'Invalid SU2 point record.');
                if numel(z)==3,j=z(3)+1;else,j=i;end
                assert(j>=1&&j<=n&&j==round(j)&&~used(j),'Invalid SU2 point ID.');P(j,:)=z(1:2);used(j)=true;
            end
            R.P=P;
        case 'NMARK'
            assert(~seenM,'Repeated NMARK.');seenM=true;n=parseCount(value);
            for k=1:n
                name=readHeader(f,'MARKER_TAG');m=parseCount(readHeader(f,'MARKER_ELEMS'));E=zeros(m,2);
                for i=1:m
                    z=sscanf(nextLine(f),'%f').';assert(numel(z)==3&&z(1)==3,'Only linear boundary edges are supported.'); E(i,:)=z(2:3)+1;
                end
                R.Markers(k)=struct('name',name,'edges',E);
            end
        otherwise,error('Unsupported SU2 header: %s. Single-zone serial input required.',key);
    end
end
assert(seenDim&&seenP&&seenT&&seenM&&~isempty(R.T)&&~isempty(R.P),'Incomplete SU2 mesh.');
assert(all(isfinite(R.P(:))),'Nonfinite point coordinates.');
assert(all(R.T(:)>=1&R.T(:)<=size(R.P,1)&R.T(:)==round(R.T(:))),'Invalid triangle node IDs.');
assert(numel(unique({R.Markers.name}))==numel(R.Markers),'Duplicate marker name.');
for i=1:numel(R.Markers),E=R.Markers(i).edges;assert(all(E(:)>=1&E(:)<=size(R.P,1)&E(:)==round(E(:))),'Invalid marker node IDs.');end
end
function line=nextLine(f)
line='';while true
    s=fgetl(f);if ~ischar(s),return;end
    s=strtrim(regexprep(s,'%.*$',''));if ~isempty(s),line=s;return;end
end
end
function val=readHeader(f,key)
s=nextLine(f);tok=regexp(s,['^' key '\s*=\s*(.*?)\s*$'],'tokens','once');assert(~isempty(tok),'Expected %s.',key);val=tok{1};
end
function n=parseCount(s)
n=str2double(s);assert(isfinite(n)&&n>=0&&n==round(n),'Invalid SU2 count: %s.',s);
end
function writeSU2(file,M)
[folder,~,~]=fileparts(char(file));if isempty(folder),folder=pwd;end
assert(isfolder(folder),'Output directory does not exist.');
tmp=[tempname(folder) '.su2']; clean=onCleanup(@()deleteIfExists(tmp));
f=fopen(tmp,'wt');assert(f>=0,'Cannot create temporary output.');
try
    fprintf(f,'NDIME= 2\nNELEM= %d\n',size(M.Triangles,1)+size(M.Quadrilaterals,1));
    T=M.Triangles-1;Q=M.Quadrilaterals-1;
    fprintf(f,'5 %d %d %d %d\n',[T (0:size(T,1)-1).'].');
    fprintf(f,'9 %d %d %d %d %d\n',[Q (size(T,1):size(T,1)+size(Q,1)-1).'].');
    fprintf(f,'NPOIN= %d\n',size(M.Points,1));
    fprintf(f,'%.17g %.17g %d\n',[M.Points (0:size(M.Points,1)-1).'].');
    fprintf(f,'NMARK= %d\n',numel(M.Markers));
    for i=1:numel(M.Markers)
        fprintf(f,'MARKER_TAG= %s\nMARKER_ELEMS= %d\n',M.Markers(i).name,size(M.Markers(i).edges,1));
        fprintf(f,'3 %d %d\n',(M.Markers(i).edges-1).');
    end
    [msg,err]=ferror(f);assert(err==0,'SU2 write failed: %s',msg);fclose(f);
catch ME
    fclose(f);rethrow(ME);
end
[ok,msg]=movefile(tmp,char(file),'f');assert(ok,'Output rename failed: %s',msg);
end
function deleteIfExists(f),if isfile(f),delete(f);end,end
function say(C,varargin),if C.VERBOSE,fprintf([varargin{1} '\n'],varargin{2:end});end,end

%% Polygonal geometry and topology
function L=orderedLoop(E)
assert(size(E,1)>=3,'A closed contour requires at least three edges.');
ids=unique(E(:)); [~,e]=ismember(E,ids); n=numel(ids);
assert(n==size(E,1)&&all(accumarray(e(:),1,[n 1])==2),'Contour is not a single degree-two loop.');
A=sparse([e(:,1);e(:,2)],[e(:,2);e(:,1)],1,n,n); L=zeros(n,1);L(1)=1;prev=0;
for i=2:n
    j=find(A(L(i-1),:));j=j(j~=prev);assert(~isempty(j),'Broken contour.');prev=L(i-1);L(i)=j(1);
end
assert(numel(unique(L))==n&&A(L(end),L(1))~=0,'Multiple or open contour components.'); L=ids(L);
end
function [V,retained]=simplifyWall(V,tol)
% Remove only points on the same straight segment, to roundoff precision.
retained=(1:size(V,1))';
changed=true;
while changed
    n=size(V,1);assert(n>=3,'Degenerate wall polygon.');
    a=V-V([n 1:n-1],:);b=V([2:n 1],:)-V;
    la=vecnorm(a,2,2);lb=vecnorm(b,2,2);
    % Test distance to the spanning line and forward orientation.
    del=abs(cross2(a,b))<=tol.*vecnorm(a+b,2,2)&sum(a.*b,2)>0;
    assert(all(la>tol&lb>tol),'Coincident wall nodes.');
    if all(del),error('Degenerate collinear wall.');end
    changed=any(del); V(del,:)=[]; retained(del)=[];
end
end
function G=curve(V)
G.V=V;G.next=V([2:end 1],:); G.D=G.next-V;G.len=vecnorm(G.D,2,2);
assert(all(G.len>0),'Zero-length curve segment.');
G.t=G.D./G.len;G.n=[G.t(:,2),-G.t(:,1)];G.s=[0;cumsum(G.len)];G.L=G.s(end);
end
function S=sourceWall(G,wall,corners)
% Keep the exact Euler subdivisions, using the simplified curve's arc coordinate.
n=size(wall,1);
first=corners(1);
P=wall([first:n 1:first-1],:);
corners=corners-first+1;
segment=repelem((1:size(G.V,1))',diff([corners;n+1]));
offset=sum((P-G.V(segment,:)).*G.t(segment,:),2);
s=[G.s(segment)+offset;G.L];
s(corners)=G.s(1:end-1);
assert(all(diff(s)>G.tol),'Euler wall nodes are unresolved in the simplified arc coordinate.');
S=struct('P',P,'s',s,'lengths',vecnorm(P([2:end 1],:)-P,2,2), ...
    'segment',segment,'corners',corners);
end
function frame=chordFrame(G)
% Arc-length weighted PCA, invariant under subdivision of straight edges.
mid=(G.V+G.next)/2; mu=sum(mid.*G.len,1)/G.L;
A=G.V-mu;B=G.next-mu;
S=(A'*(A.*G.len)+B'*(B.*G.len))/3+(A'*(B.*G.len)+B'*(A.*G.len))/6;
% Enforce covariance symmetry so roundoff cannot yield complex PCA axes.
S=(S+S.')/2;
[U,D]=eig(S);[~,j]=max(diag(D)); ex=U(:,j); ey=[-ex(2);ex(1)]; axes=[ex ey];
uv=G.V*axes; lo=min(uv,[],1);hi=max(uv,[],1);
span=hi-lo;
frame=struct('axes',axes,'center',((lo+hi)/2)*axes','length',span(1),'halfSpan',span/2);
end
function V=cavityCurve(G,C)
% Prescribe a rounded perimeter within the scaled chord-frame bounds.
% Sampling the ellipse gives bounded straight constraints for cavity extraction.
f=G.chordFrame;
radii=f.halfSpan.*[C.CAVITY_SCALE_X C.CAVITY_SCALE_Y];
angle=(0:511)'*(2*pi/512);
V=([cos(angle) sin(angle)].*radii)*f.axes'+f.center;
end
function [dist,s,idx,t,n]=nearestCurve(X,G)
% Exact nearest point on a polyline; memory O(number of query points).
np=size(X,1);d2=inf(np,1);s=zeros(np,1);idx=ones(np,1);
for i=1:size(G.V,1)
    Y=X-G.V(i,:); u=max(0,min(G.len(i),Y*G.t(i,:).'));
    q=sum((Y-u.*G.t(i,:)).^2,2); hit=q<d2;
    d2(hit)=q(hit);s(hit)=G.s(i)+u(hit);idx(hit)=i;
end
dist=sqrt(d2);t=G.t(idx,:);n=G.n(idx,:);
end
function Y=evaluateCurve(G,s)
s=mod(s,G.L);k=discretize(s,G.s);k(isnan(k))=1;Y=G.V(k,:)+(s-G.s(k)).*G.t(k,:);
end
function a=cross2(u,v),a=u(:,1).*v(:,2)-u(:,2).*v(:,1);end
function a=signedArea(V)
V=V-V(1,:);a=sum(cross2(V,V([2:end 1],:)))/2;
end
function A=triAreas(P,T),A=cross2(P(T(:,2),:)-P(T(:,1),:),P(T(:,3),:)-P(T(:,1),:))/2;end
function A=quadAreas(P,Q)
A=(cross2(P(Q(:,2),:)-P(Q(:,1),:),P(Q(:,3),:)-P(Q(:,1),:))+ ...
   cross2(P(Q(:,3),:)-P(Q(:,1),:),P(Q(:,4),:)-P(Q(:,1),:)))/2;
end
function T=orientTriangles(P,T)
if isempty(T),return;end
rev=triAreas(P,T)<0;T(rev,[2 3])=T(rev,[3 2]);
end
function Q=orientQuads(P,Q)
rev=quadAreas(P,Q)<0;Q(rev,[2 4])=Q(rev,[4 2]);
end
function tf=positiveQuads(P,Q,tol)
tf=true;
for j=1:4
    a=P(Q(:,mod(j,4)+1),:)-P(Q(:,j),:);b=P(Q(:,mod(j+1,4)+1),:)-P(Q(:,mod(j,4)+1),:);
    if any(cross2(a,b)<=tol.*max(vecnorm(a,2,2),vecnorm(b,2,2))),tf=false;return;end
end
end
function [u,counts,balance,ic]=edgeIncidence(T,Q)
E=[T(:,[1 2]);T(:,[2 3]);T(:,[3 1]);Q(:,[1 2]);Q(:,[2 3]);Q(:,[3 4]);Q(:,[4 1])];
[u,~,ic]=unique(sort(E,2),'rows');counts=accumarray(ic,1,[size(u,1) 1]);
balance=accumarray(ic,2*(E(:,1)<E(:,2))-1,[size(u,1) 1]);
end
function checkTopology(P,T,Q,markers,tol)
assert(all(isfinite(P(:))),'Nonfinite coordinates.');
used=unique([T(:);Q(:)]);assert(size(unique(P(used,:),'rows'),1)==numel(used),'Coincident active node coordinates.');
assert(all(triAreas(P,T)>0)&&positiveQuads(P,Q,tol),'Degenerate, inverted or nonconvex elements.');
[u,c,b]=edgeIncidence(T,Q);assert(all(c<=2),'Nonmanifold edges.');
assert(all(b(c==2)==0),'Invalid orientation or overlapping elements at shared edges.');
E=vertcat(markers.edges); E=sort(E,2);
assert(size(unique(E,'rows'),1)==size(E,1),'Duplicate physical marker edges.');
assert(isequal(sortrows(E),sortrows(u(c==1,:))),'Boundary mismatch, hanging edge or unmarked hole.');
assert(all(vecnorm(P(u(:,2),:)-P(u(:,1),:),2,2)>tol),'Zero-length or unresolved mesh edge.');
% The oriented physical boundary must be a collection of simple loops.
Eb=u(c==1,:);sg=b(c==1);Eb(sg<0,:)=Eb(sg<0,[2 1]);
ids=unique(Eb(:));[~,j]=ismember(Eb,ids);n=numel(ids);
assert(all(accumarray(j(:,1),1,[n 1])==1)&all(accumarray(j(:,2),1,[n 1])==1),'Boundary is not a union of oriented loops.');
next=zeros(n,1);next(j(:,1))=j(:,2);visited=false(n,1);loops={};
for i=1:n
    if visited(i),continue;end
    l=zeros(n,1);k=0;p=i;
    while ~visited(p),k=k+1;l(k)=p;visited(p)=true;p=next(p);end
    assert(p==i,'Boundary loop does not close.');V=P(ids(l(1:k)),:);checkSimple(V,tol,'Physical boundary');loops{end+1}=V; %#ok<AGROW>
end
assert(sum(cellfun(@signedArea,loops)>0)==1,'Expected one outer fluid boundary.');
areas=cellfun(@signedArea,loops);outer=loops{find(areas>0,1)};
for i=find(areas<0)
    assert(loopContains(outer,loops{i},tol),'A hole lies outside the fluid boundary.');
    for j=find(areas<0)
        if j<=i,continue;end
        assert(~loopsIntersect(loops{i},loops{j},tol)&&~any(inpolygon(loops{i}(:,1),loops{i}(:,2),loops{j}(:,1),loops{j}(:,2)))&&~any(inpolygon(loops{j}(:,1),loops{j}(:,2),loops{i}(:,1),loops{i}(:,2))), 'Physical holes intersect or nest.');
    end
end
end
function checkSimple(V,tol,label)
assert(size(V,1)>=3&&all(vecnorm(V([2:end 1],:)-V,2,2)>tol),'%s has repeated or unresolved edges.',label);
assert(abs(signedArea(V))>tol^2,'%s has zero area.',label);
assert(~selfIntersect(V,tol),'%s self-intersects or touches itself.',label);
end
function yes=selfIntersect(V,tol)
n=size(V,1);W=V([2:end 1],:);a=min(V,W);b=max(V,W);[~,order]=sort(a(:,1));yes=false;
for k=1:n
    i=order(k);j=order(k+1:end);j=j(a(j,1)<=b(i,1)+tol & b(j,2)>=a(i,2)-tol & a(j,2)<=b(i,2)+tol);
    j=j(j~=mod(i,n)+1 & j~=mod(i-2,n)+1);
    if any(segmentHits(V(i,:),W(i,:),V(j,:),W(j,:),tol)),yes=true;return;end
end
% Adjacent collinear edges may not double back.
D=W-V;D2=D([2:end 1],:);
yes=any(abs(cross2(D,D2))<=tol.*max(vecnorm(D,2,2),vecnorm(D2,2,2))&sum(D.*D2,2)<0);
end
function yes=loopsIntersect(A,B,tol)
C=B([2:end 1],:);lo=min(B,C);hi=max(B,C);yes=false;
for i=1:size(A,1)
    p=A(i,:);q=A(mod(i,size(A,1))+1,:);
    j=all(lo<=max(p,q)+tol & hi>=min(p,q)-tol,2);
    if any(segmentHits(p,q,B(j,:),C(j,:),tol)),yes=true;return;end
end
end
function hit=segmentHits(a,b,c,d,tol)
% Closed segment intersections including collinear touches, vectorized.
if isempty(c),hit=false(0,1);return;end
u=b-a;v=d-c;w=c-a;z=d-a;
e1=cross2(repmat(u,size(c,1),1),w);e2=cross2(repmat(u,size(c,1),1),z);
e3=cross2(v,a-c);e4=cross2(v,b-c); tu=tol*norm(u);tv=tol*vecnorm(v,2,2);
bbox=all(min(c,d)<=max(a,b)+tol & max(c,d)>=min(a,b)-tol,2);
hit=bbox & ((e1<=tu&e2>=-tu)|(e2<=tu&e1>=-tu)) & ((e3<=tv&e4>=-tv)|(e4<=tv&e3>=-tv));
end
function yes=loopContains(outer,inner,tol)
[in,on]=inpolygon(inner(:,1),inner(:,2),outer(:,1),outer(:,2));
yes=all(in&~on)&&~loopsIntersect(outer,inner,tol);
end
function tf=allInside(V,C,tol)
[in,on]=inpolygon(V(:,1),V(:,2),C(:,1),C(:,2));tf=in&~on;
if any(tf),d=nearestCurve(V(tf,:),curve(C));tf(tf)=d>tol;end
end
function checkWallGeometry(G,W,tol)
% Check every original geometric corner and every replacement edge.
[d,s]=nearestCurve(W,G);assert(all(d<=8*tol),'A new wall node is off the reference polygon.');
for i=1:size(G.V,1)
    assert(any(vecnorm(W-G.V(i,:),2,2)<=8*tol),'A geometric wall vertex was lost.');
end
assert(all(diff(s)>=-8*tol),'Wall parameterization is not ordered.');
mid=(W+W([2:end 1],:))/2; assert(all(nearestCurve(mid,G)<=8*tol),'A wall edge is off the reference polygon.');
assert(abs(signedArea(W)-signedArea(G.V))<=max(16*tol*G.L,eps(abs(signedArea(G.V)))*64),'Wall area changed.');
end
function [removed,outerIDs]=extractCavity(R,wallIDs,C,tol)
% Strict containment: any triangle touching or crossing the cavity is kept.
inside=allInside(R.P,C,tol); eligible=all(inside(R.T),2);
ids=find(eligible);T=R.T(ids,:);
for k=1:3
    A=R.P(T(:,k),:);B=R.P(T(:,mod(k,3)+1),:);lo=min(A,B);hi=max(A,B);
    hit=false(size(T,1),1);
    for j=1:size(C,1)
        a=C(j,:);b=C(mod(j,size(C,1))+1,:);m=find(~hit&all(lo<=max(a,b)+tol&hi>=min(a,b)-tol,2));
        hit(m)=segmentHits(a,b,A(m,:),B(m,:),tol);
    end
    eligible(ids(hit))=false;
end
% Connect all wall-adjacent cells through eligible dual-graph edges.
T=R.T;[E,~,~,ic]=edgeIncidence(T,zeros(0,4));nt=size(T,1);
owner=repmat((1:nt)',3,1);first=accumarray(ic,owner,[],@min);last=accumarray(ic,owner,[],@max);
wallEdges=sort([wallIDs wallIDs([2:end 1])],2);[ok,j]=ismember(wallEdges,E,'rows');assert(all(ok),'Wall edge is absent from input connectivity.');
seeds=unique(first(j));assert(all(eligible(seeds)),'At least one wall-adjacent triangle crosses the cavity limit. Increase cavity or use a finer input mesh.');
a=first;b=last;keep=a~=b&eligible(a)&eligible(b);g=graph(a(keep),b(keep),[],nt);labels=conncomp(g); labels=labels(:);
assert(numel(unique(labels(seeds)))==1,'Eligible wall cavity is disconnected.'); removed=eligible & labels==labels(seeds(1));
interface=E(removed(a)~=removed(b),:);
outerIDs=orderedLoop(interface);if signedArea(R.P(outerIDs,:))<0,outerIDs=flipud(outerIDs);end
checkSimple(R.P(outerIDs,:),tol,'Discrete cavity');
% Reject any other physical boundary touched by the removed elements.
for k=1:numel(R.Markers)
    if strcmp(R.Markers(k).name,'airfoil'),continue;end
    [ok,j]=ismember(sort(R.Markers(k).edges,2),E,'rows');assert(all(ok)&&~any(removed(first(j))),'Cavity touches a non-airfoil physical marker.');
end
end

%% Reference metric and shock-sensitive wall spacing
function F=referenceField(R,G,C,cavity)
T=R.T;P=R.P;A=P(T(:,1),:);B=P(T(:,2),:);D=P(T(:,3),:);
X=(A+B+D)/3;u=A-X;v=B-X;w=D-X;
a=2*(u(:,1).^2+v(:,1).^2+w(:,1).^2);
b=2*(u(:,1).*u(:,2)+v(:,1).*v(:,2)+w(:,1).*w(:,2));
c=2*(u(:,2).^2+v(:,2).^2+w(:,2).^2);
% 6*C inverse; determinant computed from triangle area to avoid cancellation.
detS=(2*cross2(B-A,D-A)).^2/3;
assert(all(detS>0),'Invalid reference metric.');
M=[c./detS,-b./detS,a./detS];
F=struct('M',M,'centers',X,'TR',triangulation(T,P),'shock',false(size(T,1),1), ...
    'shockComponents',0,'wallS',zeros(0,1),'wallH',zeros(0,1),'wallRadius',zeros(0,1), ...
    'sourceWallLength',zeros(0,1));
if ~C.SHOCK_REFINEMENT,return;end
% Limit the search to the near-airfoil region and a band beyond the cavity.
pad=max(2*C.SHOCK_MIN_NORMAL_EXTENT,.1*G.chord);
lo=min(cavity)-pad;hi=max(cavity)+pad;ids=find(all(X>=lo&X<=hi,2));
if isempty(ids),return;end
[d,s,~,t,n]=nearestCurve(X(ids,:),G);
ht=metricSize(M(ids,:),t);hn=metricSize(M(ids,:),n);
% Exclude far-field structures unrelated to the requested near-wall region.
maxD=max(nearestCurve(cavity,G))+pad;
active=hn./ht>=C.SHOCK_MIN_ANISOTROPY & d<=maxD;
J=ids(active);if isempty(J),return;end
[~,~,~,ic]=edgeIncidence(T,zeros(0,4));nt=size(T,1);own=repmat((1:nt)',3,1);
fst=accumarray(ic,own,[],@min);lst=accumarray(ic,own,[],@max);
local=zeros(nt,1);local(J)=1:numel(J);take=fst~=lst&local(fst)>0&local(lst)>0;
labels=conncomp(graph(local(fst(take)),local(lst(take)),[],numel(J)));labels=labels(:);
ds=d(active);ss=s(active);hs=ht(active);ts=t(active,:);ns=n(active,:);
% Extent measured using the projected vertices as well as centroids.
va=P(T(J,1),:)-X(J,:);vb=P(T(J,2),:)-X(J,:);vc=P(T(J,3),:)-X(J,:);
proj=[sum(va.*ns,2) sum(vb.*ns,2) sum(vc.*ns,2)];
dlo=max(0,ds+min(proj,[],2));dhi=ds+max(proj,[],2);
minD=accumarray(labels,dlo,[],@min);maxD=accumarray(labels,dhi,[],@max);
accept=(maxD-minD>=C.SHOCK_MIN_NORMAL_EXTENT)&(minD<=C.BL_THICKNESS+C.SHOCK_MIN_NORMAL_EXTENT/2);
keep=accept(labels);F.shock(J(keep))=true;F.shockComponents=nnz(accept);
% Project all accepted cells onto the wall. One local Euler wall spacing and
% the actual tangential footprint prevent isolated narrow samples being lost.
projT=[sum(va.*ts,2) sum(vb.*ts,2) sum(vc.*ts,2)];
F.wallS=mod(ss(keep),G.L);F.wallH=hs(keep);
F.sourceWallLength=G.source.lengths(discretize(F.wallS,G.source.s));
F.wallRadius=max(abs(projT(keep,:)),[],2)+F.sourceWallLength;
F.shockIds=J(keep);F.shockNormalReach=max(abs(proj(keep,:)),[],2);
say(C,'  Geometric shock candidates: %d cells in %d connected structures.',nnz(F.shock),F.shockComponents);
end
function h=metricSize(M,v)
z=M(:,1).*v(:,1).^2+2*M(:,2).*v(:,1).*v(:,2)+M(:,3).*v(:,2).^2;
h=1./sqrt(max(z,realmin));
end
function [ht,hn,isShock]=sampleMetric(F,X,t,n,fallback)
assert(ismatrix(X)&&size(X,2)==2, 'Metric query must be an N-by-2 coordinate matrix.');
assert(isequal(size(t),size(X))&&isequal(size(n),size(X))&&isequal(size(fallback),size(X)), ...
    'Metric query directions and fallback sizes must match the coordinate matrix.');
if isempty(X),ht=zeros(0,1);hn=zeros(0,1);isShock=false(0,1);return;end
id=pointLocation(F.TR,X);valid=~isnan(id);ht=fallback(:,1);hn=fallback(:,2);isShock=false(size(id));
ht(valid)=metricSize(F.M(id(valid),:),t(valid,:));hn(valid)=metricSize(F.M(id(valid),:),n(valid,:));isShock(valid)=F.shock(id(valid));
end
function [W,seg,frac,breaks]=discretizeWall(G,F,C)
% Keep each Euler node as an anchor. The shock size envelope can split an
% original edge, so wall discretization can only stay the same or get finer.
S=G.source;
W=S.P;seg=S.segment;u=S.s(1:end-1);breaks=S.corners;
if ~isempty(F.wallS)
    s=unique([u; F.wallS; mod(F.wallS-F.wallRadius,G.L); mod(F.wallS+F.wallRadius,G.L)]);
    assert(numel(s)<2e6,'Wall size field exceeds the safety point limit.');
    h=max(S.lengths)*ones(size(s));
    for j=1:numel(F.wallS)
        ds=abs(s-F.wallS(j));ds=min(ds,G.L-ds);
        hit=ds<=F.wallRadius(j)+G.tol;h(hit)=min(h(hit),F.wallH(j));
    end
    h=gradeSizes(s,h,G.L,C.TRANSITION_GROWTH_RATIO);
    s=[s;G.L];h=[h;h(1)];
    [~,bounds]=ismember(S.s,s);
    n=numel(u);positions=cell(n,1);points=cell(n,1);counts=ones(n,1);
    total=n;
    for i=1:n
        indices=bounds(i):bounds(i+1);q=s(indices);
        span=q(end)-q(1);
        positions{i}=q(1);
        points{i}=S.P(i,:);
        if min(h(indices))>=span-G.tol,continue;end
        refined=redistribute(q,min(h(indices),span),G.tol);
        inner=refined(2:end-1);counts(i)=1+numel(inner);total=total+numel(inner);
        assert(total<2e6,'Requested wall spacing exceeds the safety point limit.');
        direction=S.P(mod(i,n)+1,:)-S.P(i,:);
        positions{i}=[q(1);inner];
        points{i}=[S.P(i,:);S.P(i,:)+((inner-q(1))/span).*direction];
    end
    starts=[1;1+cumsum(counts(1:end-1))];
    W=vertcat(points{:});u=vertcat(positions{:});
    seg=repelem(S.segment,counts);breaks=starts(S.corners);
end
frac=(u-G.s(seg))./G.len(seg);
checkWallGeometry(G,W,G.tol);
end
function h=gradeSizes(s,h,L,r)
% Enforce an additive Lipschitz bound in physical arc length, equivalent
% approximately to a neighboring size ratio r for cells of local size h.
for repeat=1:2
    for i=2:numel(h),h(i)=min(h(i),h(i-1)+(r-1)*(s(i)-s(i-1)));end
    h(1)=min(h(1),h(end)+(r-1)*(L-s(end)+s(1)));
    for i=numel(h)-1:-1:1,h(i)=min(h(i),h(i+1)+(r-1)*(s(i+1)-s(i)));end
    h(end)=min(h(end),h(1)+(r-1)*(L-s(end)+s(1)));
end
end
function u=redistribute(s,h,tol)
% Integrate 1/h exactly for a piecewise linear positive size field, then
% invert analytically. Each interval is a geometrically graded spacing.
assert(all(isfinite(h)&h>tol),'Requested spacing is below geometric precision.');
d=diff(s);a=h(1:end-1);b=h(2:end);slope=(b-a)./d;
small=abs(b-a)<=1e-10.*max(a,b);I=d./a;I(~small)=log(b(~small)./a(~small))./slope(~small);
F=[0;cumsum(I)];n=max(1,ceil(F(end)));assert(n<2e6,'Requested discretization exceeds the safety point limit.');
f=linspace(0,F(end),n+1)';j=discretize(f,F);j(end)=numel(d);j(isnan(j))=1;
z=f-F(j);u=s(j)+a(j).*z;mask=~small(j);jj=j(mask);u(mask)=s(jj)+a(jj).*expm1(slope(jj).*z(mask))./slope(jj);
u(1)=s(1);u(end)=s(end);assert(all(diff(u)>tol),'Redistribution generated coincident nodes.');
end

%% Quadrilateral boundary layer
function B=boundaryLayer(G,W,seg,frac,breaks,C,requestedCavity,discreteCavity)
m=size(W,1);ng=size(G.V,1);D=C.distances;N=C.BL_N_LAYERS;
prev=[ng 1:ng-1];dotn=sum(G.n(prev,:).*G.n,2);theta=atan2(cross2(G.n(prev,:),G.n),dotn);
solidAngle=180-rad2deg(theta);fan=C.BL_FAN_ENABLE & theta>0 & solidAngle<C.BL_FAN_ANGLE;
assert(all(1+dotn(~fan)>1e-12),'Sharp corner requires an enabled fan.');
vin=zeros(ng,2);vout=vin;dirs=cell(ng,1);
for i=1:ng
    if fan(i)
        a=atan2(G.n(prev(i),2),G.n(prev(i),1));aa=linspace(a,a+theta(i),C.BL_FAN_SIZE+1)';dirs{i}=[cos(aa),sin(aa)];
        dirs{i}(1,:)=G.n(prev(i),:);dirs{i}(end,:)=G.n(i,:);
    else
        dirs{i}=(G.n(prev(i),:)+G.n(i,:))/(1+dotn(i));
    end
    vin(i,:)=dirs{i}(1,:);vout(i,:)=dirs{i}(end,:);
end
nfront=m+nnz(fan)*C.BL_FAN_SIZE;
assert(double(nfront)*N<=5e6,'Boundary layer exceeds the internal safety limit of five million front nodes.');
base=zeros(nfront,2);direction=base;first=zeros(m,1);last=first;cursor=0;
for i=1:m
    k=seg(i);j=mod(k,ng)+1;
    if i==breaks(k),u=dirs{k};else,u=(1-frac(i))*vout(k,:)+frac(i)*vin(j,:);end
    id=cursor+(1:size(u,1));first(i)=id(1);last(i)=id(end);base(id,:)=repmat(W(i,:),numel(id),1);direction(id,:)=u;cursor=id(end);
end
assert(cursor==nfront,'Internal front indexing error.');
% Check both fixed limits before allocating cells or checking every layer.
% Even with all vertices inside, a front edge can cross a concave limit.
finalFront=base+D(end)*direction;
requestedIssue=cavityFitIssue(requestedCavity,finalFront,G.tol,'Requested cavity perimeter');
discreteIssue=cavityFitIssue(discreteCavity,finalFront,G.tol,'Discrete interface of retained triangles');
if ~isempty(requestedIssue)||~isempty(discreteIssue)
    error('HybridMesh:BoundaryLayerDoesNotFit', ...
        ['The %d-layer boundary layer (thickness %.8g) does not fit the fixed cavity.\n%s%s', ...
         'Change the BL settings or explicitly change the cavity scales.'], ...
        N,D(end),requestedIssue,discreteIssue);
end
P=zeros(m+nfront*N,2);P(1:m,:)=W;Q=zeros(m*N+nnz(fan)*C.BL_FAN_SIZE*(N-.5),4);count=0;
for k=1:N
    off=m+(k-1)*nfront;idx=off+(1:nfront);P(idx,:)=base+D(k+1)*direction;V=P(idx,:);
    checkSimple(V,G.tol,sprintf('BL front %d',k));
    if k==1,old=W;else,old=P(idx-nfront,:);end
    assert(loopContains(V,old,G.tol),'BL front %d intersects or fails to enclose the previous front.',k);
    j=[2:m 1]';
    if k==1
        Q(count+(1:m),:)=[(1:m)' j off+first(j) off+last];
    else
        Q(count+(1:m),:)=[off-nfront+last off-nfront+first(j) off+first(j) off+last];
    end
    count=count+m;
    for i=1:m
        if last(i)==first(i),continue;end
        if k==1
            a=(first(i):2:last(i)-2)';nq=numel(a);
            Q(count+(1:nq),:)=[repmat(i,nq,1) off+a off+a+1 off+a+2];
        else
            a=(first(i):last(i)-1)';nq=numel(a);
            Q(count+(1:nq),:)=[off-nfront+a off-nfront+a+1 off+a+1 off+a];
        end
        count=count+nq;
    end
end
assert(count==size(Q,1),'Internal quad count error.');Q=orientQuads(P,Q);
assert(positiveQuads(P,Q,G.tol),'Boundary layer contains inverted, degenerate or nonconvex quadrangles.');
B=struct('P',P,'Q',Q,'wallIDs',(1:m)','frontIDs',(m+(N-1)*nfront+(1:nfront))');
say(C,'  %d wall nodes, %d sharp-corner fans, %d quadrangles.',m,nnz(fan),size(Q,1));
end

function issue=cavityFitIssue(limit,front,tol,label)
issue='';
[inside,on]=inpolygon(front(:,1),front(:,2),limit(:,1),limit(:,2));
if all(inside&~on)
    if ~loopsIntersect(limit,front,tol),return;end
    details='An edge of the final front crosses or touches the limit although its vertices are inside.';
else
    outside=find(~inside|on);
    distance=nearestCurve(front(outside,:),curve(limit));
    [overrun,i]=max(distance);
    point=front(outside(i),:);
    details=sprintf(['%d of %d front vertices are outside or on the limit. ', ...
        'Largest vertex overrun: %.6g at (%.8g, %.8g).'],numel(outside),size(front,1),overrun,point);
end
issue=sprintf('%s. %s\n',label,details);
end

%% Anisotropic advancing fronts and final local stitching
function [P,T,ids,D]=advanceTransition(P,ids,outer,F,C,G)
T=zeros(0,3);ids=ids(:);V=P(ids,:);O=curve(outer);n=size(V,1);hN=C.heights(end);
D=struct('Fronts',0,'StopReason','', 'FirstHeightAchieved',false,'MinFirstHeightRatio',NaN, ...
    'FirstFrontMethod','none','VertexOffsetFronts',0);
% First strip: try an outward apex per BL edge. If the midpoint front
% clips a corner or folds, try a vertex-offset front with split quads.
A=curve(V);next=[2:n 1]';ii=(1:n)';
tApex=[ii next n+ii;next n+next n+ii];
tOffset=[ii next n+next;ii n+next n+ii];
prev=[n 1:n-1];dotn=sum(A.n(prev,:).*A.n,2);
canOffset=all(1+dotn>1e-8);
if canOffset,dir=(A.n(prev,:)+A.n)./(1+dotn);end
ok=false;
for factor=[1 .8 .6 .5]
    new=(V+A.next)/2+(factor*hN)*A.n;local=[V;new];t=tApex;
    [ok,reason]=validStrip(V,new,t,local,outer,G.tol);
    if ok,D.FirstFrontMethod='edge-apex';break;end
    say(C,'  First strip (edge-apex, height ratio %.2f): %s',factor,reason);
    if canOffset
        new=V+(factor*hN)*dir;local=[V;new];t=tOffset;
        [ok,reason]=validStrip(V,new,t,local,outer,G.tol);
        if ok,D.FirstFrontMethod='vertex-offset';break;end
        say(C,'  First strip (vertex-offset, height ratio %.2f): %s',factor,reason);
    end
end
if ok
    t=orientTriangles(local,t);map=[ids;(size(P,1)+(1:n))'];P=[P;new];T=map(t);ids=map(n+1:end);
    V=new;D.Fronts=1;D.FirstHeightAchieved=factor==1;D.MinFirstHeightRatio=factor;
    say(C,'  First strip accepted: %s, height ratio %.2f.',D.FirstFrontMethod,factor);
    if factor<1,warning('HybridMesh:FirstFront','First triangular strip height reduced to %.2f of h_N to fit the fixed cavity.',factor);end
else
    D.StopReason='No comparable-height first front fits; use local stitching';
    warning('HybridMesh:FirstFront','%s. First-triangle height is an objective, not guaranteed.',D.StopReason);return;
end
prevH=factor*hN*ones(size(V,1),1);r=C.TRANSITION_GROWTH_RATIO;
maxFronts=128;
for iter=2:maxFronts
    A=curve(V);n=size(V,1);prev=[n 1:n-1];dotn=sum(A.n(prev,:).*A.n,2);
    if any(1+dotn<1e-8),D.StopReason='Sharp turn in advancing front';break;end
    dir=(A.n(prev,:)+A.n)./(1+dotn);
    nn=dir./vecnorm(dir,2,2);tt=[-nn(:,2) nn(:,1)];
    % Sample the reference normal size ahead of the current front.
    [~,hn]=sampleMetric(F,V+.5*prevH.*nn,tt,nn,[A.len prevH]);
    wanted=min(r*prevH,max(prevH/r,hn));
    clearance=nearestCurve(V,O);step=min(wanted,.42*clearance./max(vecnorm(dir,2,2),1));
    % A discontinuous source metric must not make adjacent points on the
    % same front advance by very different distances.
    step=gradeSizes(A.s(1:end-1),step,A.L,r);
    % Do not fill the last sliver with a succession of vanishing fronts.
    if any(step<max(16*G.tol,.15*wanted))||median(step./wanted)<.45
        D.StopReason='Remaining gap reserved for local stitching';break;
    end
    ok=false;usedOffset=false;
    ii=(1:n)';next=[2:n 1]';
    offsetTriangles=[ii next n+next;ii n+next n+ii];
    for trial=1:4
        trialStep=step*0.65^(trial-1);provisional=V+trialStep.*dir;
        if signedArea(provisional)<=0||selfIntersect(provisional,G.tol)||~loopContains(outer,provisional,G.tol)||~loopContains(provisional,V,G.tol),continue;end
        B=curve(provisional);
        if D.VertexOffsetFronts==0
            new=rediscretizeFront(B,A,F,C,G);
            if size(new,1)>=3&&size(new,1)<=2e6
                t=zipper(V,new,F,G.tol);
                if validStrip(V,new,t,[V;new],outer,G.tol)
                    ok=true;break;
                end
            end
        end
        % Keep the current tangential nodes if redistributing the next front
        % cannot make a valid strip. Continue normal growth before stitching.
        if validStrip(V,provisional,offsetTriangles,[V;provisional],outer,G.tol)
            new=provisional;t=offsetTriangles;usedOffset=true;ok=true;break;
        end
    end
    if ~ok,D.StopReason='No valid next front; use local stitching';break;end
    nnew=size(new,1);map=[ids;(size(P,1)+(1:nnew))'];P=[P;new];
    T=[T;map(orientTriangles([V;new],t))];ids=map(n+1:end); %#ok<AGROW>
    if usedOffset
        prevH=trialStep;D.VertexOffsetFronts=D.VertexOffsetFronts+1;
    else
        [~,sNew]=nearestCurve(new,B);prevH=interp1(B.s,[trialStep;trialStep(1)],min(B.L,max(0,sNew)),'linear');
    end
    V=new;D.Fronts=D.Fronts+1;
    say(C,'  Transition front %d: %d nodes.',D.Fronts,nnew);
end
if isempty(D.StopReason),D.StopReason='Internal front-count safety limit; use stitching';end
end
function new=rediscretizeFront(B,A,F,C,G)
% Sample vertices, midpoints, and the footprints of persistent shock cells.
s=unique([B.s(1:end-1);(B.s(1:end-1)+B.s(2:end))/2]);
shockS=[];shockH=[];shockR=[];
if any(F.shock)
    J=F.shockIds;X=F.centers(J,:);
    [d,u,~,t,n]=nearestCurve(X,B);
    ht=metricSize(F.M(J,:),t);hn=metricSize(F.M(J,:),n);
    take=d<=max(F.shockNormalReach,hn)*1.5+F.sourceWallLength;
    shockS=mod(u(take),B.L);shockH=ht(take);shockR=max(ht(take)*2,F.sourceWallLength(take)/2);
    s=unique([s;shockS;mod(shockS-shockR,B.L);mod(shockS+shockR,B.L)]);
end
j=discretize(s,B.s);j(isnan(j))=1;X=evaluateCurve(B,s);
% Previous tangential spacing is mapped by cyclic normalized arc length.
a=s/B.L*A.L;k=discretize(a,A.s);k(isnan(k))=1;old=A.len(k);
[ht,~,sh]=sampleMetric(F,X,B.t(j,:),B.n(j,:),[old old]);r=C.TRANSITION_GROWTH_RATIO;
h=min(r*old,max(old/r,ht));h(sh)=min(h(sh),ht(sh));
for i=1:numel(shockS)
    d=abs(s-shockS(i));d=min(d,B.L-d);hit=d<=shockR(i)+G.tol;h(hit)=min(h(hit),shockH(i));
end
h=gradeSizes(s,h,B.L,r);
% Resampling is allowed to bypass minor corners on a free transition front.
% The ring is checked afterwards; unlike the wall, this is not fixed geometry.
u=redistribute([s;B.L],[h;h(1)],G.tol);new=evaluateCurve(B,u(1:end-1));
end
function t=zipper(A,B,F,tol)
a=curve(A);b=curve(B);m=size(A,1);n=size(B,1);P=[A;B];t=zeros(m+n,3);i=0;j=0;
for k=1:m+n
    ia=mod(i,m)+1;ib=mod(j,n)+1;an=mod(i+1,m)+1;bn=mod(j+1,n)+1;
    ca=[ia an m+ib];cb=[ia m+bn m+ib];
    va=i<m&&triAreas(P,ca)<-tol^2;vb=j<n&&triAreas(P,cb)<-tol^2;
    if ~va&&~vb,t=zeros(0,3);return;end
    if va&&vb
        fa=a.s(i+2)/a.L;fb=b.s(j+2)/b.L;
        % A small window around the nominal arc-order merge lets the Euler
        % metric choose the better cross-front diagonal.
        window=0.5*max(a.len(ia)/a.L,b.len(ib)/b.L);
        if abs(fa-fb)<=window
            scoreA=metricEdge(F,P(an,:),P(m+ib,:));scoreB=metricEdge(F,P(ia,:),P(m+bn,:));chooseA=scoreA<=scoreB;
        else,chooseA=fa<fb;end
    else,chooseA=va;end
    if chooseA,t(k,:)=ca;i=i+1;else,t(k,:)=cb;j=j+1;end
end
end
function d=metricEdge(F,a,b)
e=b-a;mid=(a+b)/2;id=pointLocation(F.TR,mid);
if isnan(id),d=norm(e);else,M=F.M(id,:);d=sqrt(max(0,M(1)*e(1)^2+2*M(2)*prod(e)+M(3)*e(2)^2));end
end
function [ok,reason]=validStrip(A,B,T,P,outer,tol)
ok=false;reason='';
if isempty(T)||size(B,1)<3||signedArea(B)<=0,reason='empty or incorrectly oriented front';return;end
if any(vecnorm(B([2:end 1],:)-B,2,2)<=tol),reason='zero-length front edge';return;end
if selfIntersect(B,tol),reason='front self-intersection';return;end
if ~loopContains(outer,B,tol),reason='front intersects or leaves the fixed cavity';return;end
if ~loopContains(B,A,tol),reason='front intersects or fails to enclose the previous front';return;end
ar=triAreas(P,T);if any(ar>=-tol^2),reason='inverted or degenerate strip triangle';return;end
expected=signedArea(B)-signedArea(A);
if abs(-sum(ar)-expected)>max(1e-10*expected,32*tol*max(1,curveLength(B))),reason='strip area mismatch';return;end
ok=true;reason='accepted';
end
function l=curveLength(V),l=sum(vecnorm(V([2:end 1],:)-V,2,2));end
function [P,T,D]=stitch(P,innerIDs,outerIDs,R,removed,F,C,G)
% The last front and the original outer cavity interface are hard constraints.
innerIDs=innerIDs(:);outerIDs=outerIDs(:);A=P(innerIDs,:);B=P(outerIDs,:);
assert(loopContains(B,A,G.tol),'No valid annular domain for stitching.');
GA=curve(A);GB=curve(B);m=size(A,1);n=size(B,1);fixed=[innerIDs;outerIDs];
E=[(1:m)' [2:m 1]';m+(1:n)' m+[2:n 1]'];
% Reuse the Euler interior node distribution in the residual gap, especially
% the narrow shock-aligned bands, without touching either fixed boundary.
J=unique(R.T(removed,:));J=setdiff(J,fixed);X=R.P(J,:);mask=inRing(X,A,B);
J=J(mask);X=X(mask,:);
if ~isempty(X)
    [da,~,edge,ta,na]=nearestCurve(X,GA);db=nearestCurve(X,GB);
    [ht,hn]=sampleMetric(F,X,ta,na,[GA.len(edge),C.heights(end)*ones(size(X,1),1)]);
    minGap=max(8*G.tol,.08*min(ht,hn));keep=da>minGap&db>minGap;J=J(keep);X=X(keep,:);
end
% Add candidate apexes at the first available height if they fit and are
% separated from the fixed interfaces. These are free stitching nodes.
seed=(A+GA.next)/2+C.heights(end)*GA.n;seed=seed(inRing(seed,A,B),:);
if ~isempty(seed)
    da=nearestCurve(seed,GA);db=nearestCurve(seed,GB);seed=seed(da>8*G.tol&db>8*G.tol,:);
end
if ~isempty(X)&&~isempty(seed)
    tr=delaunayTriangulation(unique([A;B;X],'rows','stable'));[~,dd]=nearestNeighbor(tr,seed);seed=seed(dd>max(8*G.tol,.15*C.heights(end)),:);
end
local=[A;B;X;seed];[~,ia]=unique(local,'rows','stable');assert(all(ismember((1:m+n)',ia)),'Duplicate fixed stitching coordinates.');
local=local(ia,:);
% Point IDs are maintained exactly. Remove duplicate optional points only.
map0=[fixed;J;zeros(size(seed,1),1)];map=map0(ia);newCount=0;
for pass=0:3
    DT=delaunayTriangulation(local,E);
    assert(isequal(DT.Points,local),'Delaunay changed or merged the input point set.');
    t=DT.ConnectivityList;center=(local(t(:,1),:)+local(t(:,2),:)+local(t(:,3),:))/3;
    t=t(inRing(center,A,B),:);t=orientTriangles(local,t);
    assert(~isempty(t),'Stitching produced no triangles.');
    [ue,counts,bal]=edgeIncidence(t,zeros(0,4));
    assert(all(counts<=2)&&all(bal(counts==2)==0)&&isequal(sortrows(ue(counts==1,:)),sortrows(sort(E,2))), 'Stitching does not conform to both fixed interfaces.');
    assert(all(triAreas(local,t)>0),'Invalid stitching triangles.');
    expected=signedArea(B)-signedArea(A);assert(abs(sum(triAreas(local,t))-expected)<=max(1e-10*expected,32*G.tol*max(1,GB.L)),'Stitching area mismatch.');
    if pass==3,break;end
    % Local insertion only: refine over-large metric-area cells, never split
    % a constrained edge. This is intentionally a bounded stitching heuristic.
    center=(local(t(:,1),:)+local(t(:,2),:)+local(t(:,3),:))/3;
    id=pointLocation(F.TR,center);valid=~isnan(id);ratio=zeros(size(id));
    M=F.M(id(valid),:);detM=max(0,M(:,1).*M(:,3)-M(:,2).^2);
    aa=triAreas(local,t);ratio(valid)=aa(valid).*sqrt(detM)/(sqrt(3)/4);
    cand=center(ratio>4,:);if isempty(cand),break;end
    [da,~,edge,ta,na]=nearestCurve(cand,GA);db=nearestCurve(cand,GB);
    [ht,hn]=sampleMetric(F,cand,ta,na,[GA.len(edge),C.heights(end)*ones(size(cand,1),1)]);
    good=min(da,db)>max(8*G.tol,.12*min(ht,hn));cand=cand(good,:);
    if isempty(cand),break;end
    assert(size(local,1)+size(cand,1)<2e6,'Stitching point count exceeds safety limit.');
    local=[local;cand];map=[map;zeros(size(cand,1),1)];newCount=newCount+size(cand,1); %#ok<AGROW>
end
[local,t]=refineStitchNormal(local,t,E(m+1:end,:),C,G);
map(end+1:size(local,1),1)=0;
% Drop unused free points; fixed vertices necessarily occur in the constraints.
used=unique(t(:));add=used(map(used)==0);map(add)=size(P,1)+(1:numel(add))';P=[P;local(add,:)];T=map(t);
D=struct('ReusedEulerNodes',nnz(ismember(used,find(map0(ia)>0 & (1:numel(ia))'>m+n))), ...
    'InsertedNodes',numel(add),'RefinementCandidates',newCount,'Triangles',size(T,1));
say(C,'  Stitching: %d triangles, %d added nodes.',size(T,1),numel(add));
end
function [P,T]=refineStitchNormal(P,T,outerEdges,C,G)
% Split overlong internal edges in the wall-normal direction. The two
% boundaries stay locked, including the first triangles at the Euler side.
r=C.TRANSITION_GROWTH_RATIO-1;
outerEdges=sort(outerEdges,2);
for pass=1:5
    [edges,counts,~,ic]=edgeIncidence(T,zeros(0,4));
    outer=ismember(edges,outerEdges,'rows');
    triangleEdges=reshape(ic,[],3);
    protected=triangleEdges(any(outer(triangleEdges),2),:);
    counts(protected(:))=0;
    free=find(counts==2);
    a=P(edges(free,1),:);b=P(edges(free,2),:);
    mid=(a+b)/2;
    [d,~,~,~,normal]=nearestCurve(mid,G);
    limit=C.heights(end)+r*max(0,d-C.BL_THICKNESS);
    split=abs(sum((b-a).*normal,2))>1.8*limit;
    if ~any(split),break;end
    assert(size(P,1)+nnz(split)<2e6,'Normal stitch refinement exceeds the safety point limit.');
    added=zeros(size(edges,1),1);
    added(free(split))=size(P,1)+(1:nnz(split))';
    P=[P;mid(split,:)]; %#ok<AGROW>
    M=reshape(added(ic),[],3);
    count=sum(M>0,2);
    unchanged=T(count==0,:);
    parts=cell(3,1);
    for j=1:3
        k=mod(j,3)+1;
        l=mod(k,3)+1;
        one=count==1&M(:,j)>0;
        two=count==2&M(:,j)>0&M(:,k)>0;
        a=T(one,j);b=T(one,k);c=T(one,l);ab=M(one,j);
        x=T(two,j);y=T(two,k);z=T(two,l);xy=M(two,j);yz=M(two,k);
        parts{j}=[a ab c;ab b c;x xy z;xy yz z;xy y yz];
    end
    allSplit=count==3;
    V=T(allSplit,:);midIDs=M(allSplit,:);
    T=[unchanged;vertcat(parts{:}); ...
        V(:,1) midIDs(:,1) midIDs(:,3); V(:,2) midIDs(:,2) midIDs(:,1); ...
        V(:,3) midIDs(:,3) midIDs(:,2); midIDs];
end
end
function tf=inRing(X,A,B)
[ib,ob]=inpolygon(X(:,1),X(:,2),B(:,1),B(:,2));[ia,oa]=inpolygon(X(:,1),X(:,2),A(:,1),A(:,2));tf=ib&~ob&~ia&~oa;
end
function [M,map]=compactMesh(P,T,Q,markers)
used=unique([T(:);Q(:)]);map=zeros(size(P,1),1);map(used)=1:numel(used);
M=struct('Points',P(used,:),'Triangles',map(T),'Quadrilaterals',map(Q),'Markers',markers);
for i=1:numel(markers),M.Markers(i).edges=map(markers(i).edges);assert(all(M.Markers(i).edges(:)>0),'Orphan physical boundary.');end
assert(numel(unique([M.Triangles(:);M.Quadrilaterals(:)]))==size(M.Points,1),'Orphan node after compaction.');
end

%% Visualization (base MATLAB)
function viewMesh(ax,P,T,Q,wall,label,G)
cla(ax);hold(ax,'on');
if ~isempty(T),patch(ax,'Faces',T,'Vertices',P,'FaceColor','none','EdgeColor',[.49 .54 .61],'LineWidth',.3);end
if ~isempty(Q),patch(ax,'Faces',Q,'Vertices',P,'FaceColor','none','EdgeColor',[.02 .49 .42],'LineWidth',.35);end
plotLoop(ax,wall,'-k');axis(ax,'equal');lo=min(G.V)-.25*G.chord;hi=max(G.V)+.25*G.chord;xlim(ax,[lo(1) hi(1)]);ylim(ax,[lo(2) hi(2)]);
title(ax,label,'Interpreter','none');xlabel(ax,'x');ylabel(ax,'y');drawnow limitrate;
end
function plotLoop(ax,V,style),plot(ax,[V(:,1);V(1,1)],[V(:,2);V(1,2)],style,'LineWidth',1.1);end
