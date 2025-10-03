function [XX YY ZZ]=gridplot(x,y,z,xlab,ylab,zlab,plotwhat)
%Generate the grid variables; Make a plot for the function fz
%x=[x1;x2;x3...], y=[y1;y2;y3...], z=[z1;z2;z3...]
%where z1=fz(x1,y1), z2=fz(x2,y2),...
xmin=min(x);xmax=max(x);ymin=min(y);ymax=max(y);
xsub=x;xsub(x==xmin)=[];dx=min(xsub)-xmin;
%min(xsub) record the second minimum value of x vector
ysub=y;ysub(y==ymin)=[];dy=min(ysub)-ymin;
%min(ysub) record the second minimum value of y vector
xpts=round((xmax-xmin)/dx)+1;
ypts=round((ymax-ymin)/dy)+1;

[XX,YY] = meshgrid(linspace(xmin,xmax,xpts),linspace(ymin,ymax,ypts));

%create the grid points for plotted data
Fz=TriScatteredInterp(x,y,z,'natural');
%or one can also use
%Fz=scatteredInterpolant(x,y,z,'natural');

ZZ=Fz(XX,YY);
%create the corresponding (to XX YY grid) plotted function
if nargin==7
    switch plotwhat % what kind of figure will be plotted
        case 'contourf'
            contourf(XX,YY,ZZ,90,'linestyle','none');
            colormap(hot(100));colorbar;
            xlabel(xlab);ylabel(ylab);zlabel(zlab);title(zlab);
            axis tight;
            caxis([min(z) max(z)]);
        case 'mesh'
            mesh(XX,YY,ZZ);
            xlabel(xlab);ylabel(ylab);zlabel(zlab);
            axis tight;
            caxis([min(z) max(z)]);
        case 'meshc'
            meshc(XX,YY,ZZ);
            xlabel(xlab);ylabel(ylab);zlabel(zlab);
            axis tight;
            caxis([min(z) max(z)]);
        case 'surf'
            surf(XX,YY,ZZ,'FaceColor','red','EdgeColor','none')
            camlight left;lighting phong;
            xlabel(xlab);ylabel(ylab);zlabel(zlab);
            axis tight;
            caxis([min(z) max(z)]);
    end
end