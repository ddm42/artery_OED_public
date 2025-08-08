function lineplot = plotLineTemp(xdata, ydata, Xlabel, Ylabel, Title, Linewidth, Linetype, Xlim, Ylim )

if norm(Linewidth) ~= 0
    plot(xdata, ydata,Linetype,'linewidth',Linewidth);
else
    plot(xdata, ydata)
end
hold on
xlabel(Xlabel); ylabel(Ylabel);
if norm(Xlim) ~= 0
    xlim([Xlim(1,1) Xlim(1,2)]);
end
if norm(Ylim) ~= 0
    ylim([Ylim(1,1) Ylim(1,2)]);
end
title(Title);
set(gca,'Fontsize',12); set(gca,'Fontweight','bold');

return