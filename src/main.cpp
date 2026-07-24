#include "main_window.h"

#include <QApplication>
#include <QStyleFactory>

int main(int argc, char* argv[]) {
#if QT_VERSION < QT_VERSION_CHECK(6, 0, 0)
    QCoreApplication::setAttribute(Qt::AA_EnableHighDpiScaling);
    QCoreApplication::setAttribute(Qt::AA_UseHighDpiPixmaps);
#endif
    QApplication application(argc, argv);
    QCoreApplication::setOrganizationName(QStringLiteral("OpticalMetrology"));
    QCoreApplication::setApplicationName(QStringLiteral("InterferometerFilterQt"));
    QCoreApplication::setApplicationVersion(QStringLiteral("2.5.4.1"));

    if (QStyleFactory::keys().contains(QStringLiteral("Fusion"))) {
        application.setStyle(QStyleFactory::create(QStringLiteral("Fusion")));
    }

    MainWindow window;
    window.show();
    return application.exec();
}
