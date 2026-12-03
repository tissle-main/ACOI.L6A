using ACOI.L6A.Components.Services;
using ApexCharts;
using Microsoft.Extensions.Logging;

namespace ACOI.L6A;

public static class MauiProgram
{
    public static MauiApp CreateMauiApp()
    {
        var builder = MauiApp.CreateBuilder();
        builder
            .UseMauiApp<App>()
            .ConfigureFonts(fonts =>
            {
                fonts.AddFont("OpenSans-Regular.ttf", "OpenSansRegular");
            });

        builder.Services.AddMauiBlazorWebView();

#if DEBUG
		builder.Services.AddBlazorWebViewDeveloperTools();
		builder.Logging.AddDebug();
#endif
        builder.Services.AddApexChartsMaui();
        builder.Services.AddSingleton<AdaptiveFilterService>();
        return builder.Build();
    }
}
