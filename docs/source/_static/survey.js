(() => {
    const showSurvey = () => {
        const dialog = document.querySelector(".survey-dialog");
        const sessionKey = "riskfolio-survey-shown";
        try {
            if (sessionStorage.getItem(sessionKey)) return;
        } catch (error) {
            console.warn("Could not read survey session state:", error);
        }

        dialog.querySelector("iframe").src = dialog.querySelector("iframe").dataset.src;
        dialog.querySelector(".survey-dialog__close").addEventListener("click", () => {
            dialog.close();
        });
        dialog.addEventListener("keydown", (event) => {
            if (event.key === "Escape") {
                event.preventDefault();
                dialog.close();
            }
        });
        dialog.showModal();
        try {
            sessionStorage.setItem(sessionKey, "true");
        } catch (error) {
            console.warn("Could not save survey session state:", error);
        }
    };

    if (document.readyState === "loading") {
        document.addEventListener("DOMContentLoaded", showSurvey);
    } else {
        showSurvey();
    }
})();
